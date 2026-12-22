"""Strict, budgeted, disk-cached HTTP range file for a trusted bigWig parser.

Only whole checked pages are cached. A missing cache page is never zero-filled.
Offline replay fails on absent pages; it cannot quietly contact the publisher.
"""
from __future__ import annotations
import hashlib
import io
import json
import os
import re
import time
import threading
from datetime import datetime, timezone
from pathlib import Path
import requests

METH = Path(__file__).resolve().parents[1]
PAGE_SIZE = 16384

def sha_bytes(value: bytes) -> str:
    return hashlib.sha256(value).hexdigest()

def utc() -> str:
    return datetime.now(timezone.utc).isoformat()

def save_json(path: Path, value):
    tmp = path.with_suffix(path.suffix + '.partial')
    tmp.write_text(json.dumps(value, indent=2, sort_keys=True) + '\n', encoding='utf-8')
    os.replace(tmp, path)

class Budget:
    def __init__(self, max_new_bytes=384 * 1024**2, per_file=16 * 1024**2, ledger=None):
        self.maximum = max_new_bytes
        self.per_file = per_file
        self.ledger = Path(ledger or METH / 'qa' / 'engine' / 'network_budget.json')
        self.ledger.parent.mkdir(parents=True, exist_ok=True)
        self.network_bytes = 0
        self.per_url = {}
        self.lock=threading.RLock()
        self.reserved={}
        if self.ledger.exists():
            prior=json.loads(self.ledger.read_text())
            self.network_bytes=prior['network_bytes'];self.per_url=prior['per_url']


            for url,count in prior.get('reserved',{}).items():
                self.network_bytes+=count;self.per_url[url]=self.per_url.get(url,0)+count
            if prior.get('reserved'):self._save()
        else:
            if any((METH/'data'/'ranges').glob('*/batch_requests.jsonl')):
                raise RuntimeError('Missing byte-budget ledger with batched request history; refuse an uncertain budget reconstruction')

            for log in (METH/'data'/'ranges').glob('*/requests.jsonl'):
                for line in log.read_text().splitlines():
                    entry=json.loads(line)
                    amount=entry.get('bytes',0)
                    self.network_bytes+=amount
                    self.per_url[entry['url']]=self.per_url.get(entry['url'],0)+amount
            self._save()

    def _save(self):
        save_json(self.ledger, {'network_bytes':self.network_bytes,'per_url':self.per_url,
            'total_limit_bytes':self.maximum,'per_file_limit_bytes':self.per_file,'updated_utc':utc(),
            'reserved':self.reserved,
            'concurrency':'one acquisition process; thread-synchronized reservations, maximum four distinct-URL track workers'})

    def preflight(self,url,count):
        with self.lock:
            if self.network_bytes+sum(self.reserved.values())+count>self.maximum or self.per_url.get(url,0)+self.reserved.get(url,0)+count>self.per_file:
                raise RuntimeError('Next HTTP range would exceed cumulative byte budget')

    def reserve(self,url,count):
        with self.lock:
            self.preflight(url,count)
            self.reserved[url]=self.reserved.get(url,0)+count
            self._save()

    def release(self,url,charge_unused=False):
        with self.lock:
            unused=self.reserved.pop(url,0)
            if charge_unused:
                self.network_bytes+=unused;self.per_url[url]=self.per_url.get(url,0)+unused
            self._save()

    def charge(self, url, count):
        with self.lock:
            if count>self.reserved.get(url,0):raise RuntimeError('Body exceeded reserved range budget')
            self.reserved[url]-=count
            self.network_bytes += count
            self.per_url[url] = self.per_url.get(url, 0) + count
            self._save()
            if self.network_bytes > self.maximum or self.per_url[url] > self.per_file:
                raise RuntimeError('HTTP payload byte budget exceeded; acquisition stopped')

class CheckedRangeFile(io.RawIOBase):
    def __init__(self, url, cache_root=None, budget=None, offline=False):
        super().__init__()
        if not url.startswith('https://pub-data.faryabilab.com/wugb/'):
            raise ValueError('Unexpected source host or URL scheme')
        self.url = url
        self.name = url
        self.mode = 'rb'
        self.key = hashlib.sha256(url.encode()).hexdigest()[:20] + f'_p{PAGE_SIZE}'
        self.directory = Path(cache_root or METH / 'data' / 'ranges') / self.key
        self.directory.mkdir(parents=True, exist_ok=True)
        self.meta_path = self.directory / 'identity.json'
        self.log_path = self.directory / 'requests.jsonl'
        self.identity = json.loads(self.meta_path.read_text()) if self.meta_path.exists() else None
        if self.identity and self.identity['url'] != url:
            raise RuntimeError('Cache identity URL mismatch')
        self.position = 0
        self.offline = offline
        self.budget = budget or Budget()
        self.session = requests.Session()
        self.session.headers.update({'Accept-Encoding': 'identity', 'User-Agent': 'HPAP-methylation-coverage-pilot/1.0'})
        self.cache_hits = 0
        self.network_pages = 0
        self.page_reads = set()
        self.memory_pages = {}
        if self.identity is None:
            self._page(0)

    def readable(self): return True
    def seekable(self): return True
    def writable(self): return False
    def tell(self): return self.position
    def seek(self, offset, whence=0):
        if whence == 0: target = offset
        elif whence == 1: target = self.position + offset
        elif whence == 2: target = self.identity['total_bytes'] + offset
        else: raise ValueError('Invalid whence')
        if target < 0: raise ValueError('Negative seek')
        self.position = target
        return self.position

    def _log(self, entry):
        with self.log_path.open('a', encoding='utf-8') as handle:
            handle.write(json.dumps(entry, sort_keys=True) + '\n')

    def _page(self, index):
        self.page_reads.add(index)
        if index in self.memory_pages:
            self.cache_hits+=1
            return self.memory_pages[index]
        binary = self.directory / f'{index:08d}.bin'
        proof = binary.with_suffix('.json')
        if binary.exists() and proof.exists():
            if self.identity is None: raise RuntimeError('Cache pages present without source identity')
            data = binary.read_bytes()
            recorded = json.loads(proof.read_text())
            if len(data) != recorded['bytes'] or sha_bytes(data) != recorded['sha256']:
                raise RuntimeError(f'Corrupt checked cache page: {binary}')
            if recorded['url'] != self.url or recorded['page'] != index:
                raise RuntimeError('Cache page source mismatch')
            expected_start=index*PAGE_SIZE
            expected_end=min(expected_start+PAGE_SIZE,self.identity['total_bytes'])-1
            if recorded['start']!=expected_start or recorded['end']!=expected_end or recorded['bytes']!=expected_end-expected_start+1:
                raise RuntimeError('Cache page coordinate/length identity mismatch')
            if any(recorded.get(k)!=self.identity[k] for k in ['etag','last_modified']):
                raise RuntimeError('Cache page source version mismatch')
            self.cache_hits += 1
            self.memory_pages[index]=data
            return data
        if self.offline:
            raise RuntimeError(f'Offline replay requires absent page {index} for {self.url}')
        start = index * PAGE_SIZE
        end = start + PAGE_SIZE - 1
        if self.identity:
            if start >= self.identity['total_bytes']: return b''
            end = min(end, self.identity['total_bytes'] - 1)
        self.budget.preflight(self.url,end-start+2)
        headers = {'Range': f'bytes={start}-{end}'}
        if self.identity:

            tag=self.identity['etag']
            headers['If-Range'] = tag if tag and not tag.startswith('W/') else self.identity['last_modified']
            if not headers['If-Range']: raise RuntimeError('No strong If-Range validator available')
        last_error = None
        for attempt in range(3):
            entry = {'url': self.url, 'start': start, 'end_requested': end, 'attempt': attempt + 1, 'utc': utc()}
            self.budget.reserve(self.url,end-start+2)
            request_ok=False
            try:
                with self.session.get(self.url, headers=headers, stream=True, timeout=(20, 90)) as response:
                    entry['status'] = response.status_code
                    if response.status_code != 206:
                        raise RuntimeError(f'Expected HTTP206; got {response.status_code}, response body deliberately not consumed')
                    if response.url != self.url:
                        raise RuntimeError('Unexpected source redirect')
                    content_range = response.headers.get('Content-Range', '')
                    match = re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)', content_range)
                    if not match: raise RuntimeError('Missing or invalid Content-Range')
                    got_start, got_end, total = map(int, match.groups())
                    expected_end = min(end, total - 1)
                    if got_start != start or got_end != expected_end:
                        raise RuntimeError(f'Wrong returned range: {content_range}')
                    size = got_end - got_start + 1
                    if size < 1 or size > PAGE_SIZE:
                        raise RuntimeError('Invalid range payload length')
                    if response.headers.get('Content-Encoding', 'identity') != 'identity':
                        raise RuntimeError('Encoded range response is not supported')
                    if response.headers.get('Content-Length') and int(response.headers['Content-Length']) != size:
                        raise RuntimeError('Content-Length disagrees with Content-Range')
                    identity = {'url': self.url, 'total_bytes': total, 'cache_page_size': PAGE_SIZE,
                        'etag': response.headers.get('ETag', ''), 'last_modified': response.headers.get('Last-Modified', ''),
                        'first_checked_utc': self.identity['first_checked_utc'] if self.identity else utc(),
                        'scope': 'Range identity only; no complete-file publisher checksum verified'}
                    if not identity['etag'] and not identity['last_modified']:
                        raise RuntimeError('Publisher supplies no range-file version validator')
                    if self.identity:
                        for field in ['url', 'total_bytes', 'etag', 'last_modified']:
                            if identity[field] != self.identity[field]: raise RuntimeError('Source identity changed: ' + field)
                    chunks = []
                    received = 0
                    while received<size:
                        chunk=response.raw.read(min(16384,size-received),decode_content=False)
                        if not chunk:break
                        self.budget.charge(self.url, len(chunk))
                        received += len(chunk)
                        if received > size: raise RuntimeError('Range body exceeds declared length')
                        chunks.append(chunk)
                    extra=response.raw.read(1,decode_content=False)
                    if extra:
                        self.budget.charge(self.url,1)
                        raise RuntimeError('Range body exceeds declared length')
                    data = b''.join(chunks)
                    if received != size: raise RuntimeError(f'Truncated range payload: {received}/{size}')
                    if self.identity is None:
                        self.identity = identity
                        save_json(self.meta_path, identity)
                    digest = sha_bytes(data)
                    tmp = binary.with_suffix('.partial')
                    tmp.write_bytes(data)
                    os.replace(tmp, binary)
                    save_json(proof, {'url': self.url, 'page': index, 'start': start, 'end': got_end,
                        'bytes': size, 'sha256': digest, 'utc': utc(), 'etag': identity['etag'], 'last_modified': identity['last_modified']})
                    self.network_pages += 1
                    self.memory_pages[index]=data
                    entry.update({'bytes': size, 'sha256': digest, 'content_range': content_range, 'ok': True})
                    self._log(entry)
                    request_ok=True
                    return data
            except Exception as error:
                last_error = error
                entry.update({'ok': False, 'error': repr(error)})
                self._log(entry)
                if isinstance(error, (OSError, RuntimeError)) and not isinstance(error, requests.RequestException):

                    raise
                if attempt < 2: time.sleep(1 + attempt)
            finally:


                self.budget.release(self.url,charge_unused=not request_ok)
        raise RuntimeError('Failed range request') from last_error

    def read(self, size=-1):
        remaining = max(0, self.identity['total_bytes'] - self.position)
        if size is None or size < 0:

            raise RuntimeError('Unbounded read deliberately disabled')
        size = min(size, remaining)
        if size > 8 * 1024**2: raise RuntimeError('Single parser read exceeds 8MiB')
        result = []
        while size:
            page_index, offset = divmod(self.position, PAGE_SIZE)
            page = self._page(page_index)
            take = min(size, len(page) - offset)
            if take <= 0: raise RuntimeError('Unexpected short cache page')
            result.append(page[offset:offset+take])
            self.position += take
            size -= take
        return b''.join(result)

    def readinto(self, buffer):
        data = self.read(len(buffer))
        buffer[:len(data)] = data
        return len(data)

    def close(self):
        if not self.closed:
            self.session.close()
        super().close()

    def report(self):
        return {'url': self.url, 'cache_key': self.key, 'source_bytes': self.identity['total_bytes'],
            'unique_pages_touched': len(self.page_reads), 'cache_hits': self.cache_hits,
            'new_pages': self.network_pages, 'new_network_bytes': self.budget.per_url.get(self.url, 0),
            'offline': self.offline, 'identity': self.identity}
