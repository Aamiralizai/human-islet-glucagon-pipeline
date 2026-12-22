"""Outcome-blind technical calibration of bounded bulk-RNA BAM windows.

All coordinates in manifests are GRCh38 one-based inclusive except window_start0/
window_end0. Counts are evidence diagnostics; coordinate collapse is NOT molecule
deduplication and control ratios do NOT identify mature isoform fractions.
"""
from __future__ import annotations

import sys
sys.dont_write_bytecode = True
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from release_inputs import calibration_donors
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import csv
import gzip
import hashlib
import importlib.util
import json
import math
import os
import re
import shutil
import statistics
import tempfile

CAL = Path(__file__).resolve().parents[1]
PILOT = CAL.parent / "SLC7A2_splicing_pilot_2026-12-15"
TMP = CAL / "data/tmp"
TMP.mkdir(parents=True, exist_ok=True)
for variable in ("TMP", "TEMP", "MPLCONFIGDIR"):
    os.environ[variable] = str(TMP)
tempfile.tempdir = str(TMP)
METHOD_DIR = PILOT / "perturbation_metadata/bam_range_method"
METHOD_FILE = METHOD_DIR / "bam_range.py"
FROZEN_METHOD_SHA256 = "8a52cac016a00949a2b2fbe0afd273eb23ff526c136a1cfb3b1703ede27c9ee7"
FROZEN_CONTROLS_SHA256 = "169c8af9e9178be342d8bf04b6682f0d237994b3323c41a60a3657d11411365f"
FROZEN_PROPOSED_GATES_SHA256 = "40aa01f1c05ca0b35bb7f3259d90827442f7faad816c421d79ad1e06a22d9656"
SOURCE_MANIFEST = PILOT / "annotation/additional_bulk_source_audit/priority_pilot_manifest.tsv"
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def load_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".part")
    partial.write_text(json.dumps(value, indent=2, allow_nan=False), encoding="utf-8")
    partial.replace(path)


def tsv_rows(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write_tsv(path, rows, fields=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        fields = list(rows[0]) if rows else []
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", extrasaction="raise")
        writer.writeheader()
        writer.writerows(rows)


def reader_module():
    if digest(METHOD_FILE) != FROZEN_METHOD_SHA256:
        raise RuntimeError("Sealed pilot reader signature changed; refusing execution")
    spec = importlib.util.spec_from_file_location("sealed_bam_range", METHOD_FILE)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    required = ("HTTPRangeSource", "BGZFReader", "bam_header", "bai_index", "select_chunks", "region_records")
    if not all(hasattr(module, name) for name in required):
        raise RuntimeError("Frozen reader API mismatch")
    return module


def source_rows():
    rows = {row["donor"]: row for row in tsv_rows(SOURCE_MANIFEST)}
    if set(rows) != set(calibration_donors()):
        raise ValueError("Source donor manifest differs from the prespecified four")
    return rows


def pilot_sam(donor):
    return METHOD_DIR / f"extractions/{donor}.chr8_17549000_17561000.sam.gz"


def verify_pilot_sam(donor):
    path = pilot_sam(donor)
    provenance = load_json(str(path) + ".provenance.json")
    expected = provenance.get("output_sha256", provenance.get("output_SAM_gzip_sha256"))
    if not expected or digest(path) != expected:
        raise ValueError("Old regional SAM checksum mismatch: " + donor)
    if provenance["metadata"]["BAM_url"] != source_rows()[donor]["BAM_url"]:
        raise ValueError("Old SAM source identity mismatch")
    return provenance


def canonical_signature(provenance):
    request = provenance["BAM_HTTP_requests"][0]
    headers = {k.lower(): v for k, v in request["headers"].items()}
    return {"etag": headers.get("etag"), "last_modified": headers.get("last-modified")}


def acquisition_session(donor, maximum_mib):
    """Fresh identity probe, verified durable page cache and complete bounded BAI."""
    method = reader_module()
    metadata = source_rows()[donor]
    old = verify_pilot_sam(donor)
    old_signature = canonical_signature(old)
    folder = CAL / "data/range_cache" / donor
    folder.mkdir(parents=True, exist_ok=True)

    class DurableSource(method.HTTPRangeSource):
        def __init__(self):
            super().__init__(metadata["BAM_url"], expected_size=int(metadata["BAM_bytes_advertised"]),
                             page_bytes=65536, max_transfer_bytes=maximum_mib * 1024 * 1024,
                             cache_pages=128, timeout=60)
            self.cache_reused = []
            self.identity_checked = False

        def _page(self, start):
            if start in self.cache:
                return super()._page(start)
            raw_path = folder / f"BAM_page_{start}.bin"
            sidecar = raw_path.with_suffix(".json")
            if self.identity_checked and raw_path.exists() and sidecar.exists():
                item = load_json(sidecar)
                raw = raw_path.read_bytes()
                if (item["url"] == self.url and item["etag"] == self.etag
                        and item["last_modified"] == self.last_modified
                        and item["sha256"] == hashlib.sha256(raw).hexdigest()
                        and item["start"] == start and item["bytes"] == len(raw)):
                    self.cache[start] = raw
                    self.cache_reused.append({"path": str(raw_path), **item})
                    return raw
                raise RuntimeError("Existing cache identity/checksum mismatch")
            raw = super()._page(start)
            if old_signature["etag"] != self.etag or old_signature["last_modified"] != self.last_modified:
                raise RuntimeError("Current BAM differs from the prior pilot object signature")
            self.identity_checked = True
            raw_path.write_bytes(raw)
            write_json(sidecar, {"url": self.url, "etag": self.etag,
                                "last_modified": self.last_modified, "start": start,
                                "bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest()})
            return raw

    source = DurableSource()
    reader = method.BGZFReader(source, max_cached_blocks=256)
    header = method.bam_header(reader)
    old_header = METHOD_DIR / f"extractions/{donor}.header.sam"
    if old_header.exists() and header.text.rstrip("\n") != old_header.read_text(encoding="utf-8").rstrip("\n"):
        raise ValueError("Current header differs from sealed prior pilot header")
    index_path = folder / "complete_index.bam.bai"
    index_meta_path = folder / "complete_index.provenance.json"
    if index_path.exists() and index_meta_path.exists():
        index_meta = load_json(index_meta_path)
        if (index_meta["url"] != metadata["BAI_url_verified"]
                or index_meta["BAM_etag"] != source.etag
                or digest(index_path) != index_meta["sha256"]):
            raise ValueError("Index cache identity/checksum mismatch")
        raw_index = index_path.read_bytes()
        index_meta = {**index_meta, "reused_verified_local_index": True}
    else:
        index_source = method.HTTPRangeSource(metadata["BAI_url_verified"], max_transfer_bytes=20*1024*1024)
        raw_index = index_source.small_complete(maximum=16*1024*1024)
        index_meta = {"url": metadata["BAI_url_verified"], "BAM_etag": source.etag,
                      "sha256": hashlib.sha256(raw_index).hexdigest(), "bytes": len(raw_index),
                      "retrieved_utc": datetime.now(timezone.utc).isoformat(),
                      "HTTP_requests": index_source.log, "complete_download": True,
                      "publisher_MD5_verified": False, "reused_verified_local_index": False}
        index_path.write_bytes(raw_index)
        write_json(index_meta_path, index_meta)
    index = method.bai_index(raw_index)
    if len(index["references"]) != len(header.references):
        raise ValueError("BAI/BAM reference dictionary count mismatch")
    return method, metadata, source, reader, header, index, index_meta


def control_specs(manifest):
    if digest(manifest) != FROZEN_CONTROLS_SHA256:
        raise RuntimeError("Frozen control manifest checksum mismatch; panel replacement is prohibited")
    rows = tsv_rows(manifest)
    specs = []
    for row in rows:
        def number(name):
            return int(row[name])
        strand = row["strand"]
        exons = {"U": (number("upstream_exon_start1"), number("upstream_exon_end1")),
                 "M": (number("exon_start1"), number("exon_end1")),
                 "D": (number("downstream_exon_start1"), number("downstream_exon_end1"))}
        def intron(first, second):
            low, high = sorted((first, second))
            if low[1] >= high[0] - 1:
                raise ValueError("Invalid consecutive exon/intron coordinates")
            return [low[1]+1, high[0]-1]
        edges = {"ingress": intron(exons["U"], exons["M"]),
                 "egress": intron(exons["M"], exons["D"])}
        for name, coords in edges.items():
            if coords != [number(name+"_intron_start1"),number(name+"_intron_end1")]:
                raise ValueError("Transcript-oriented edge does not match frozen coordinates")
        specs.append({"event_id": row["control_id"], "gene_name": row["gene_name"],
                      "chrom": row["chrom"], "strand": strand, "kind": "constitutive_control",
                      "exons": exons, "edges": edges,
                      "window_start0": number("window_start0"), "window_end0": number("window_end0"),
                      "source_manifest": str(manifest), "source_manifest_sha256": digest(manifest)})
    if not specs or len({s["event_id"] for s in specs}) != len(specs):
        raise ValueError("Control manifest empty or identifiers not unique")
    return specs


def slc_spec():
    return {"event_id": "SLC7A2_A_B_event", "gene_name": "SLC7A2", "chrom": "chr8", "strand": "+",
            "kind": "target_alternative_event", "window_start0": 17548999, "window_end0": 17561000,
            "exons": {"U": [17551764,17551986], "B": [17554560,17554699],
                      "A": [17554946,17555082], "D": [17558295,17558397]},
            "edges": {"UA": [17551987,17554945], "UB": [17551987,17554559],
                      "AD": [17555083,17558294], "BD": [17554700,17558294],
                      "DE": [17558398,17560327], "BA": [17554700,17554945],
                      "UD": [17551987,17558294]}}


def acquire(donor, specs, maximum_mib=128):
    method, metadata, source, reader, header, index, index_meta = acquisition_session(donor, maximum_mib)
    result = {"donor": donor, "source_metadata": metadata, "method_sha256": FROZEN_METHOD_SHA256,
              "retrieved_utc": datetime.now(timezone.utc).isoformat(), "full_BAM_MD5_verified": False,
              "provider_full_BAM_MD5_unverified": metadata["BAM_MD5_advertised_not_full_verified"],
              "complete_BAM_download": False, "complete_index": index_meta,
              "source_manifest_sha256": digest(SOURCE_MANIFEST), "windows": []}
    try:
        for event in specs:
            output = CAL / "data/control_windows" / donor / (event["event_id"] + ".sam.gz")
            output.parent.mkdir(parents=True, exist_ok=True)
            provenance_path = Path(str(output) + ".provenance.json")
            query = [event["chrom"], event["window_start0"], event["window_end0"]]
            if output.exists() and provenance_path.exists():
                previous = load_json(provenance_path)
                if (previous["query_0based_half_open"] != query or previous["BAM_url"] != source.url
                        or previous["BAM_etag"] != source.etag or previous["output_sha256"] != digest(output)):
                    raise ValueError("Regional output provenance mismatch")
                result["windows"].append({**previous, "reused_verified_output": True})
                continue
            reference_id = next(i for i, ref in enumerate(header.references) if ref[0] == event["chrom"])
            if not 0 <= query[1] < query[2] <= min(2**29, header.references[reference_id][1]):
                raise ValueError("Control interval is outside BAI/reference bounds")
            chunks = method.select_chunks(index, reference_id, query[1], query[2])
            block_begin = len(reader.block_log)
            request_begin = len(source.log)
            count = 0
            partial = Path(str(output) + ".part")
            with partial.open("wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as stream:
                stream.write(header.text.encode())
                if header.text and not header.text.endswith("\n"):
                    stream.write(b"\n")
                for _, record in method.region_records(reader, header, index, reference_id, query[1], query[2], max_records=2_000_000):
                    stream.write(record["sam"].encode())
                    count += 1
            partial.replace(output)
            item = {"donor": donor, "event_id": event["event_id"], "query_0based_half_open": query,
                    "BAM_url": source.url, "BAM_etag": source.etag, "BAM_last_modified": source.last_modified,
                    "selected_virtual_chunks": chunks, "regional_alignment_records": count,
                    "output_sha256": digest(output), "full_BAM_MD5_verified": False,
                    "fetched_BGZF_blocks": reader.block_log[block_begin:],
                    "HTTP_requests_during_window": source.log[request_begin:],
                    "BGZF_CRC_ISIZE_verified": True, "complete_BAM_download": False,
                    "control_manifest_sha256": event["source_manifest_sha256"]}
            write_json(provenance_path, item)
            result["windows"].append(item)
            print(json.dumps({"donor": donor, "event": event["event_id"], "records": count,
                              "BAM_transferred_bytes_so_far": source.transferred}), flush=True)
        result["status"] = "complete"
    except Exception as error:
        result["status"] = "failed_no_complete_output_claim"
        result["error"] = repr(error)
        raise
    finally:
        result.update(BAM_transferred_bytes=source.transferred, BAM_HTTP_requests=source.log,
                      verified_cached_pages_reused=source.cache_reused,
                      all_decoded_BGZF_blocks=reader.block_log,
                      BAM_signature={"etag": source.etag, "last_modified": source.last_modified})
        write_json(CAL / f"data/acquisition_{donor}.json", result)
    return result


def parse_alignment(fields):
    flag, pos, mapq = int(fields[1]), int(fields[3]), int(fields[4])
    ops = [(int(length), op) for length, op in CIGAR.findall(fields[5])]
    if ops and "".join(str(length)+op for length, op in ops) != fields[5]:
        raise ValueError("Malformed CIGAR")
    tags = {field[:2]: field[5:] for field in fields[11:] if len(field) >= 5 and field[2] == ":"}
    ref = pos
    blocks, junctions = [], []
    for i, (length, op) in enumerate(ops):
        if op in "M=X":
            blocks.append((ref, ref+length-1))
        if op == "N":
            left = right = 0
            for other_length, other_op in reversed(ops[:i]):
                if other_op not in "M=X":
                    break
                left += other_length
            for other_length, other_op in ops[i+1:]:
                if other_op not in "M=X":
                    break
                right += other_length
            junctions.append((ref, ref+length-1, left, right))
        if op in "MDN=X":
            ref += length
    reasons = []
    if flag & 4:
        reasons.append("unmapped")
    if flag & (256 | 2048):
        reasons.append("non_primary")
    if tags.get("NH") != "1":
        reasons.append("NH_not_1")
    if mapq < 20:
        reasons.append("MAPQ_below_20")
    return {"qname": fields[0], "flag": flag, "chrom": fields[2], "pos1": pos, "end1": ref-1,
            "mapq": mapq, "cigar": fields[5], "seq": fields[9], "NH": tags.get("NH", "missing"),
            "reverse": bool(flag & 16), "blocks": blocks, "junctions": junctions,
            "filter_reasons": reasons, "read_length": len(fields[9]) if fields[9] != "*" else 0}


def read_sam(path):
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        for line in stream:
            if not line.startswith("@"):
                yield parse_alignment(line.rstrip("\n").split("\t"))


def interval_union_length(intervals):
    total, last = 0, None
    for start, end in sorted(intervals):
        if last is None or start > last:
            total += end-start+1
            last = end
        elif end > last:
            total += end-last
            last = end
    return total


def coverage_summary(records, start1, end1, strand):
    length = end1-start1+1
    difference = [0] * (length+1)
    fragments = defaultdict(list)
    starts = set()
    aligned = 0
    forward = reverse = 0
    for record in records:
        pieces = []
        for first, last in record["blocks"]:
            first, last = max(first,start1), min(last,end1)
            if first <= last:
                pieces.append((first,last))
                difference[first-start1] += 1
                difference[last-start1+1] -= 1
        if pieces:
            fragments[record["qname"]].extend(pieces)
            starts.add((record["pos1"],record["reverse"]))
            aligned += 1
            reverse += record["reverse"]
            forward += not record["reverse"]
    depth, cumulative = [], 0
    for delta in difference[:-1]:
        cumulative += delta
        depth.append(cumulative)
    width = min(25,length)
    first_depth = sum(depth[:width])/width
    last_depth = sum(depth[-width:])/width
    if strand == "-":
        first_depth, last_depth = last_depth, first_depth
    return {"length": length, "alignment_records_overlapping": aligned,
            "unique_fragments_overlapping": len(fragments), "distinct_start_orientation": len(starts),
            "mean_alignment_depth": sum(depth)/length,
            "mean_fragment_depth": sum(interval_union_length(pieces) for pieces in fragments.values())/length,
            "transcript_5prime_25nt_mean_depth": first_depth, "transcript_3prime_25nt_mean_depth": last_depth,
            "forward_alignment_records": forward, "reverse_alignment_records": reverse,
            "zero_depth_fraction": sum(d == 0 for d in depth)/length}


def edge_stats(records, coordinates, anchor):
    all_support, filtered_support, selected = [], [], []
    first, last = coordinates
    for record in records:
        for begin, end, left, right in record["junctions"]:
            if (begin,end) == (first,last):
                obs = {**record, "left_anchor": left, "right_anchor": right}
                all_support.append(obs)
                if not record["filter_reasons"]:
                    filtered_support.append(obs)
                    if min(left,right) >= anchor:
                        selected.append(obs)
    names = {r["qname"] for r in selected}
    by_start = defaultdict(set)
    for record in selected:
        by_start[(record["pos1"],record["reverse"])].add(record["qname"])
    start_counts = sorted((len(v) for v in by_start.values()), reverse=True)
    ranked_starts = sorted(by_start.values(), key=len, reverse=True)
    top_two_names = set().union(*ranked_starts[:2]) if ranked_starts else set()
    align_signatures = {(r["pos1"],r["reverse"],r["cigar"]) for r in selected}
    sequences = {(r["seq"],r["reverse"]) for r in selected}
    def median(values):
        values = sorted(values)
        if not values:
            return None
        n = len(values)
        return (values[(n-1)//2]+values[n//2])/2
    stats = {"all_alignment_records": len(all_support), "primary_NH1_MAPQ20_alignment_records": len(filtered_support),
             "anchor_passing_alignment_records": len(selected), "unique_QNAME_fragments": len(names),
             "distinct_alignment_start_orientation": len(by_start),
             "distinct_start_orientation_CIGAR_signatures": len(align_signatures),
             "distinct_sequence_orientation_signatures": len(sequences),
             "top_start_fragment_share": start_counts[0]/len(names) if names else None,
             "top_two_start_fragment_share": len(top_two_names)/len(names) if names else None,
             "alignment_forward": sum(not r["reverse"] for r in selected),
             "alignment_reverse": sum(r["reverse"] for r in selected),
             "duplicate_flag_alignment_records": sum(bool(r["flag"] & 1024) for r in selected),
             "left_anchor_min": min((r["left_anchor"] for r in selected), default=None),
             "left_anchor_median": median([r["left_anchor"] for r in selected]),
             "right_anchor_min": min((r["right_anchor"] for r in selected), default=None),
             "right_anchor_median": median([r["right_anchor"] for r in selected])}
    return stats, all_support, selected


def safe_ratio(a,b):
    return a/b if b else None


def quantify_one(donor, event, path):
    records = list(read_sam(path))
    valid = [r for r in records if not r["filter_reasons"]]
    edges, details, coverage = [], [], []
    for name, coords in event["edges"].items():
        for anchor in (10,12):
            stats, all_support, selected = edge_stats(records, coords, anchor)
            stats["gene_sense_alignment_records"] = stats["alignment_forward"] if event["strand"] == "+" else stats["alignment_reverse"]
            stats["gene_antisense_alignment_records"] = stats["alignment_reverse"] if event["strand"] == "+" else stats["alignment_forward"]
            edges.append({"donor": donor, "event_id": event["event_id"], "gene_name": event["gene_name"],
                          "kind": event["kind"], "chrom": event["chrom"], "strand": event["strand"],
                          "edge": name, "intron_start1": coords[0], "intron_end1": coords[1],
                          "minimum_anchor": anchor, **stats})
            if anchor == 12:
                for record in all_support:
                    details.append({"donor": donor,"event_id": event["event_id"], "edge": name,
                        "qname": record["qname"], "pos1": record["pos1"], "reverse": record["reverse"],
                        "cigar": record["cigar"], "sequence_sha256": hashlib.sha256(record["seq"].encode()).hexdigest(),
                        "NH": record["NH"], "MAPQ": record["mapq"],
                        "left_anchor": record["left_anchor"], "right_anchor": record["right_anchor"],
                        "mapping_filter_reasons": ";".join(record["filter_reasons"]),
                        "passes_anchor12": not record["filter_reasons"] and min(record["left_anchor"],record["right_anchor"]) >= 12})
    for name, coords in event["exons"].items():
        coverage.append({"donor": donor,"event_id": event["event_id"], "gene_name": event["gene_name"],
                         "interval": name, "interval_type": "exon", "start1": coords[0], "end1": coords[1],
                         **coverage_summary(valid,*coords,event["strand"])})
    for name, coords in event["edges"].items():


        segments = [tuple(coords)]
        for exon_first, exon_last in event["exons"].values():
            new = []
            for first,last in segments:
                if exon_last < first or exon_first > last:
                    new.append((first,last))
                else:
                    if first < exon_first:
                        new.append((first,exon_first-1))
                    if exon_last < last:
                        new.append((exon_last+1,last))
            segments = new
        for j,segment in enumerate(segments):
            coverage.append({"donor": donor,"event_id": event["event_id"], "gene_name": event["gene_name"],
                             "interval": name+f"_intron_exonfree_{j+1}", "interval_type": "local_exon_free_intron",
                             "start1": segment[0], "end1": segment[1],
                             **coverage_summary(valid,*segment,event["strand"])})
    qc = {"donor": donor,"event_id": event["event_id"], "input_sha256": digest(path),
          "alignment_records": len(records), "eligible_mapping_alignment_records": len(valid),
          "eligible_unique_QNAME_fragments": len({r["qname"] for r in valid}),
          "read_length_counts": dict(Counter(r["read_length"] for r in records)),
          "flag_counts": dict(Counter(r["flag"] for r in records)),
          "mapping_filter_reason_counts_nonexclusive": dict(Counter(reason for r in records for reason in r["filter_reasons"])),
          "counts_are_technical_evidence_not_biological_replicates": True}
    return edges,details,coverage,qc


def summarize_ratios(edges):
    rows = []
    groups = defaultdict(dict)
    for row in edges:
        groups[(row["donor"],row["event_id"],row["minimum_anchor"])][row["edge"]] = row
    for (donor,event,anchor),values in groups.items():
        for count_type in ("unique_QNAME_fragments", "distinct_alignment_start_orientation"):
            if "ingress" in values:
                a,b = (values[e][count_type] for e in ("ingress","egress"))
                rows.append({"donor": donor,"event_id": event,"minimum_anchor": anchor,
                             "diagnostic_count_type": count_type,"comparison": "constitutive_ingress_vs_egress",
                             "first_count": a,"second_count": b,"first_over_second": safe_ratio(a,b),
                             "first_share": safe_ratio(a,a+b),
                             "log2_ratio_pseudocount_0_5": math.log2((a+.5)/(b+.5))})
            else:
                for label,first,second in (("A_ingress_share","UA","UB"),("A_egress_share","AD","BD"),
                                           ("total_ingress_vs_total_egress","UA+UB","AD+BD"),
                                           ("A_ingress_vs_A_egress","UA","AD"),
                                           ("B_ingress_vs_B_egress","UB","BD")):
                    a = sum(values[e][count_type] for e in first.split("+"))
                    b = sum(values[e][count_type] for e in second.split("+"))
                    rows.append({"donor": donor,"event_id": event,"minimum_anchor": anchor,
                                 "diagnostic_count_type": count_type,"comparison": label,
                                 "first_count": a,"second_count": b,"first_over_second": safe_ratio(a,b),
                                 "first_share": safe_ratio(a,a+b),
                                 "log2_ratio_pseudocount_0_5": math.log2((a+.5)/(b+.5))})
    return rows


def control_summaries(edges):
    grouped = defaultdict(dict)
    for row in edges:
        if row["kind"] == "constitutive_control" and row["minimum_anchor"] == 12:
            grouped[(row["donor"],row["gene_name"],row["event_id"])][row["edge"]] = row
    controls = []
    for (donor,gene,event),values in grouped.items():
        ingress,egress = values["ingress"],values["egress"]
        controls.append({"donor":donor,"gene_name":gene,"event_id":event,
                         "ingress":ingress["unique_QNAME_fragments"],"egress":egress["unique_QNAME_fragments"],
                         "raw_I_over_E":safe_ratio(ingress["unique_QNAME_fragments"],egress["unique_QNAME_fragments"]),
                         "ingress_starts":ingress["distinct_alignment_start_orientation"],
                         "egress_starts":egress["distinct_alignment_start_orientation"],
                         "start_I_over_E":safe_ratio(ingress["distinct_alignment_start_orientation"],
                                                    egress["distinct_alignment_start_orientation"])})
    donors = []
    for donor in calibration_donors():
        rows = [row for row in controls if row["donor"]==donor]
        if rows:
            raw = [row["raw_I_over_E"] for row in rows if row["raw_I_over_E"] is not None]
            collapsed = [row["start_I_over_E"] for row in rows if row["start_I_over_E"] is not None]
            donors.append({"donor":donor,"frozen_controls_retained":len(rows),
                           "raw_I_over_E_median":statistics.median(raw),"raw_I_over_E_min":min(raw),
                           "raw_I_over_E_max":max(raw),"start_I_over_E_median":statistics.median(collapsed),
                           "start_I_over_E_min":min(collapsed),"start_I_over_E_max":max(collapsed),
                           "not_an_inferential_confidence_interval":True})
    return controls,donors


def verify_acquisition_artifacts(specs):
    """Recheck persistent regional outputs, source identities and byte-range hashes."""
    checks = []
    def check(name,condition):
        checks.append({"test":name,"passed":bool(condition)})
        if not condition:
            raise AssertionError(name)
    check("frozen_reader_source",digest(METHOD_FILE)==FROZEN_METHOD_SHA256)
    for donor in calibration_donors():
        master = load_json(CAL/f"data/acquisition_{donor}.json")
        signature = canonical_signature(verify_pilot_sam(donor))
        check(donor+"_complete_all_twelve_windows",master["status"]=="complete" and len(master["windows"])==len(specs)==12)
        check(donor+"_same_BAM_object_as_sealed_pilot",master["BAM_signature"]==signature)
        check(donor+"_no_full_BAM_integrity_claim",master["full_BAM_MD5_verified"] is False and master["complete_BAM_download"] is False)
        check(donor+"_range_byte_accounting",sum(r["bytes"] for r in master["BAM_HTTP_requests"])==master["BAM_transferred_bytes"])
        folder = CAL/"data/range_cache"/donor
        for request in master["BAM_HTTP_requests"]:
            page = folder/f"BAM_page_{request['start']}.bin"
            check(donor+f"_BAM_page_{request['start']}_hash",digest(page)==request["sha256"])
            check(donor+f"_BAM_page_{request['start']}_bounded206",request["status"]==206 and page.stat().st_size==request["bytes"])
        index = (folder/"complete_index.bam.bai").read_bytes()
        index_meta = master["complete_index"]
        check(donor+"_complete_BAI_hash_magic",index[:4]==b"BAI\1" and hashlib.sha256(index).hexdigest()==index_meta["sha256"])
        for request in index_meta["HTTP_requests"]:
            check(donor+f"_BAI_range_{request['start']}_hash",
                  hashlib.sha256(index[request["start"]:request["stop"]+1]).hexdigest()==request["sha256"])
        for event in specs:
            output = CAL/"data/control_windows"/donor/(event["event_id"]+".sam.gz")
            item = load_json(str(output)+".provenance.json")
            check(donor+"_"+event["event_id"]+"_output_hash",digest(output)==item["output_sha256"])
            check(donor+"_"+event["event_id"]+"_coordinates",item["query_0based_half_open"]==
                  [event["chrom"],event["window_start0"],event["window_end0"]])
            check(donor+"_"+event["event_id"]+"_frozen_manifest",item["control_manifest_sha256"]==FROZEN_CONTROLS_SHA256)
            with gzip.open(output,"rt",encoding="utf-8") as stream:
                observed = sum(not line.startswith("@") for line in stream)
            check(donor+"_"+event["event_id"]+"_complete_gzip_record_count",observed==item["regional_alignment_records"])
        check(donor+"_all_decoded_BGZF_CRC_ISIZE",all(b["crc32_verified"] and b["isize_verified"] for b in master["all_decoded_BGZF_blocks"]))
    result = {"passed":len(checks),"failed":0,"checks":checks,
              "full_BAM_MD5_verified":False,"engine_sha256":digest(__file__)}
    write_json(CAL/"qa/engine_acquisition_artifact_verification.json",result)
    return {"passed":len(checks),"failed":0}


def quantify(specs=None):
    gates_file = CAL/"design_review/PROPOSED_GATES_v1.json"
    if specs and digest(gates_file) != FROZEN_PROPOSED_GATES_SHA256:
        raise RuntimeError("The proposed outcome-blind guardrails were altered after freeze")
    all_edges, all_details, all_coverage, all_qc = [], [], [], []
    for donor in calibration_donors():
        verify_pilot_sam(donor)
        events = [(slc_spec(),pilot_sam(donor))]
        for event in specs or []:
            events.append((event,CAL / "data/control_windows" / donor / (event["event_id"]+".sam.gz")))
        for event,path in events:
            if not path.exists():
                raise FileNotFoundError(path)
            edges,details,coverage,qc = quantify_one(donor,event,path)
            all_edges.extend(edges)
            all_details.extend(details)
            all_coverage.extend(coverage)
            all_qc.append(qc)
    out = CAL / "results/controls"
    write_tsv(out/"junction_measurements.tsv",all_edges)
    write_tsv(out/"junction_alignment_details.tsv",all_details)
    write_tsv(out/"local_coverage.tsv",all_coverage)
    write_tsv(out/"local_evidence_ratios_DIAGNOSTIC_ONLY.tsv",summarize_ratios(all_edges))
    write_json(out/"regional_mapping_QC.json",all_qc)
    if specs:
        control_table,donor_table = control_summaries(all_edges)
        write_tsv(out/"constitutive_two_flank_summary_DIAGNOSTIC_ONLY.tsv",control_table)
        write_tsv(out/"per_library_control_distribution_DIAGNOSTIC_ONLY.tsv",donor_table)
    write_json(CAL/"qa/engine_quantification_provenance.json",{
        "engine_sha256": digest(__file__),"method_sha256": FROZEN_METHOD_SHA256,
        "source_manifest_sha256": digest(SOURCE_MANIFEST),
        "controls_manifest_sha256": specs[0]["source_manifest_sha256"] if specs else None,
        "proposed_guardrails_sha256": digest(gates_file) if specs else None,
        "quantified_utc": datetime.now(timezone.utc).isoformat(),
        "donors": calibration_donors(),"events_per_donor": len(specs or [])+1,
        "AA_or_disease_models_fit": False,"mature_isoform_fraction_estimated": False,
        "coordinate_collapse_is_not_molecular_deduplication": True,
        "control_ratios_are_not_gene_specific_capture_corrections": True,
        "filter": "primary mapped; NH:i:1; MAPQ>=20; exact N; contiguous M/=X anchors>=12 (10 sensitivity)",
        "fragment_key": "exact QNAME within donor/event/edge/anchor; paired overlaps count once",
        "start_collapse_key": "genomic alignment start + orientation within donor/event/edge/anchor",
        "read_orientation_is_not_inferred_library_strandedness": True,
        "temporary_directory": str(TMP),"pilot_modules_bytecode_disabled": sys.dont_write_bytecode})
    return {"junction_rows": len(all_edges),"detail_rows": len(all_details),"coverage_rows": len(all_coverage)}


def selftest():
    outcomes = []
    def check(name,condition):
        outcomes.append({"test": name,"passed": bool(condition)})
        if not condition:
            raise AssertionError(name)
    def sam(qname="a",flag=0,pos=100,cigar="30M100N70M",nh=1,mapq=60):
        return parse_alignment([qname,str(flag),"chr1",str(pos),str(mapq),cigar,"*","0","0","A"*100,"*",f"NH:i:{nh}"])
    record = sam()
    check("one_based_exact_intron",record["junctions"]==[(130,229,30,70)])
    check("split_match_operations_contiguous_anchor",sam(cigar="20M10=100N20X50M")["junctions"]==[(130,229,30,70)])
    check("insertion_interrupts_contiguous_anchor",sam(cigar="25M1I4M100N70M")["junctions"]==[(129,228,4,70)])
    check("NH_filter",sam(nh=2)["filter_reasons"]==["NH_not_1"])
    check("secondary_filter",sam(flag=256)["filter_reasons"]==["non_primary"])
    check("supplementary_filter",sam(flag=2048)["filter_reasons"]==["non_primary"])
    check("MAPQ_filter",sam(mapq=19)["filter_reasons"]==["MAPQ_below_20"])
    pair = [sam("fragment",flag=65),sam("fragment",flag=129)]
    stats,_,_ = edge_stats(pair,[130,229],12)
    check("paired_records_distinct_from_QNAME_fragments",stats["anchor_passing_alignment_records"]==2 and stats["unique_QNAME_fragments"]==1)
    duplicate = [sam("a"),sam("b")]
    stats,_,_ = edge_stats(duplicate,[130,229],12)
    check("coordinate_sensitivity_not_QNAME_count",stats["unique_QNAME_fragments"]==2 and stats["distinct_alignment_start_orientation"]==1)
    coverage = coverage_summary(pair,100,129,"+")
    check("mate_overlap_coverage_union",coverage["mean_alignment_depth"]==2 and coverage["mean_fragment_depth"]==1)
    check("interval_union_inclusive",interval_union_length([(1,3),(3,5),(8,8)])==6)
    expected = dict(zip(calibration_donors(), ([186,26,41,0,392], [91,4,8,6,214],
                                               [43,1,14,0,117], [280,48,48,22,571])))
    for donor in calibration_donors():
        verify_pilot_sam(donor)
        rows,_,_,_ = quantify_one(donor,slc_spec(),pilot_sam(donor))
        observed = [next(r["unique_QNAME_fragments"] for r in rows if r["edge"]==edge and r["minimum_anchor"]==12)
                    for edge in ("UA","UB","AD","BD","DE")]
        check(donor+"_reproduces_sealed_canonical_counts",observed==expected[donor])
    manifest = CAL/"controls/selected_control_manifest.tsv"
    if manifest.exists():
        specs = control_specs(manifest)
        check("frozen_panel_contains_all_twelve_controls",len(specs)==12)
        check("negative_strand_controls_follow_transcript_entry_and_exit",all(
            event["edges"]["ingress"][0]>event["exons"]["M"][1]
            and event["edges"]["egress"][1]<event["exons"]["M"][0]
            for event in specs if event["strand"]=="-"))
    write_json(CAL/"qa/engine_tests.json",{"tests": outcomes,"passed": len(outcomes),"failed": 0,
               "engine_sha256": digest(__file__),"method_sha256": FROZEN_METHOD_SHA256})
    return {"passed": len(outcomes),"failed": 0}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command",choices=("selftest","quantify-slc","acquire-controls","quantify-all","verify-artifacts"))
    parser.add_argument("--control-manifest",type=Path)
    parser.add_argument("--donor",choices=calibration_donors())
    parser.add_argument("--maximum-bam-mib-per-donor",type=int,default=128)
    args = parser.parse_args()
    if args.command == "selftest":
        result = selftest()
    elif args.command == "quantify-slc":
        result = quantify()
    else:
        if not args.control_manifest:
            parser.error("--control-manifest is required")
        specs = control_specs(args.control_manifest)
        if args.command == "quantify-all":
            result = quantify(specs)
        elif args.command == "verify-artifacts":
            result = verify_acquisition_artifacts(specs)
        else:
            donors = (args.donor,) if args.donor else calibration_donors()
            result = [acquire(donor,specs,args.maximum_bam_mib_per_donor) for donor in donors]
            result = [{"donor": r["donor"],"status": r["status"],"windows": len(r["windows"]),
                       "BAM_transferred_bytes": r["BAM_transferred_bytes"]} for r in result]
    print(json.dumps(result,indent=2),flush=True)


if __name__ == "__main__":
    main()
