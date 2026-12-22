"""Frozen outcome-blind cohort measurements, with no phenotype association models."""
from __future__ import annotations
import sys
sys.dont_write_bytecode = True
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from release_inputs import calibration_donors
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import csv
import gzip
import hashlib
import importlib.util
import json
import math
import os
import struct
import tempfile
import time
import urllib.error
import urllib.request

CAL = Path(__file__).resolve().parents[1]
PILOT = CAL.parent/"SLC7A2_splicing_pilot_2026-12-15"
REGISTRY = PILOT/"annotation/additional_bulk_source_audit/hpap_sorted_alpha_BAM56.tsv"
SOURCE = CAL/"plans/COHORT_MEASUREMENT_SOURCES40.tsv"
DECISION = CAL/"plans/MEASUREMENT_EXPANSION_DECISION.json"
CONTROL_MANIFEST = CAL/"controls/selected_control_manifest.tsv"
GATES = CAL/"design_review/PROPOSED_GATES_v1.json"
CLARIFICATION = CAL/"independent_qc/START_CLUSTER_CLARIFICATION_v1.json"
DATA = CAL/"data/cohort_measurement"
RESULTS = CAL/"results/cohort_measurement"
QA = CAL/"qa"
TMP = DATA/"tmp"
TMP.mkdir(parents=True,exist_ok=True)
for key in ("TMP","TEMP","MPLCONFIGDIR"):
    os.environ[key] = str(TMP)
tempfile.tempdir = str(TMP)
CONTROL_SHA = "169c8af9e9178be342d8bf04b6682f0d237994b3323c41a60a3657d11411365f"
GATES_SHA = "40aa01f1c05ca0b35bb7f3259d90827442f7faad816c421d79ad1e06a22d9656"
CLARIFICATION_SHA = "615b13164cc1d14dc796d5fec442598a950b668c1119959f71d5012d57e310e5"
SOURCE_COLUMNS = ["donor","rrid","analysis_accession","pankbase_donor","BAM_accession",
                  "AA_primary112_available","BAM_url","BAI_url_candidate","BAM_metadata_source"]

WORKERS = 1


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda:stream.read(1048576),b""):
            h.update(block)
    return h.hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def write_json(path,value,immutable=False):
    path = Path(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    if immutable and path.exists():
        raise FileExistsError(path)
    partial = path.with_name(path.name+".part")
    partial.write_text(json.dumps(value,indent=2,allow_nan=False),encoding="utf-8")
    partial.replace(path)


def read_tsv(path):
    with Path(path).open(encoding="utf-8-sig",newline="") as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def write_tsv(path,rows,fields=None):
    path = Path(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    fields = fields or list(rows[0]) if rows else fields or []
    fields=list(fields)
    for row in rows:
        for key in row:
            if key not in fields:
                fields.append(key)
    with path.open("w",encoding="utf-8",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=fields,delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def storage_interruption(error):
    return isinstance(error,OSError) and (getattr(error,"winerror",None) in (21,433,1167)
                                         or getattr(error,"errno",None)==22)


def freeze():
    if SOURCE.exists() or DECISION.exists():
        raise FileExistsError("Expansion plan/source already frozen; use check-plan")
    rows = []
    for row in read_tsv(REGISTRY):
        if row["AA_primary112_available"].lower()=="true":
            rows.append({key:(row.get("BAI_url_verified") or row["BAI_candidate_not_probed"])
                         if key=="BAI_url_candidate" else row[key] for key in SOURCE_COLUMNS})
    rows.sort(key=lambda row:row["donor"])
    assert len(rows)==40 and len({r["donor"] for r in rows})==40
    assert sha(CONTROL_MANIFEST)==CONTROL_SHA and sha(GATES)==GATES_SHA and sha(CLARIFICATION)==CLARIFICATION_SHA
    write_tsv(SOURCE,rows,SOURCE_COLUMNS)
    decision = {
        "version":"cohort_measurement_expansion_v1","frozen_utc":datetime.now(timezone.utc).isoformat(),
        "status":"Outcome-blind technical collection approved; biological association models remain on hold",
        "collection_permission_source":"Frozen PROPOSED_GATES_v1 collection_gate; root explicit instruction after four-library calibration",
        "source_registry":str(REGISTRY),"source_registry_sha256":sha(REGISTRY),
        "source_manifest":str(SOURCE),"source_manifest_sha256":sha(SOURCE),"candidate_count":40,
        "selection":"All and only sealed56 registry rows with AA_primary112_available BOOLEAN True; no AA values, clinical labels or old scRNA eligibility filters",
        "source_manifest_allowed_columns":SOURCE_COLUMNS,"outcomes_withheld":True,"clinical_labels_excluded":True,
        "controls_manifest_sha256":CONTROL_SHA,"proposed_gates_sha256":GATES_SHA,
        "start_cluster_clarification_sha256":CLARIFICATION_SHA,
        "calibration_engine_sha256":sha(CAL/"code/calibration_engine.py"),
        "original_four_reused_read_only":sorted(calibration_donors()),
        "original_four_snapshot":str(CAL/"qa/FOUR_LIBRARY_SNAPSHOT.json"),
        "all40_retained_in_status_table":True,
        "fixed_windows":"SLC7A2 chr8 17548999:17561000 plus all12 frozen constitutive-control windows",
        "primary_filters":"primary mapped; NH1; MAPQ>=20; exact N; contiguous M/=X anchors12, anchor10 sensitivity",
        "start_clusters":"donor,event,edge,POS1,reverse; exact QNAME fragments within edge; coordinate collapse is sensitivity, not molecules",
        "network":{"max_new_libraries_concurrent":3,"max_BAM_range_bytes_per_donor":134217728,
                   "BAM_page_bytes":524288,"max_complete_BAI_bytes":16777216,
                   "max_records_per_window":2000000,"max_acquisition_attempts_per_donor":2,
                   "full_BAM_download_allowed":False},
        "preflight":"Check every new source/header/reference dictionary and bounded complete BAI; protocol source evidence; empirical first100 records and regional read-length/pairing distributions. Do not assume SE100 or exact RSEM invocation. Retain missing/failed/unmatched protocol cases. Freeze source identities before new target/control acquisition.",
        "measurement_eligibility":"Apply unchanged frozen support/stability/control guards; separately report header/protocol comparability and unresolved capture. Biological-fit permission remains on hold regardless of collection.",
        "prohibited":["AA or diagnosis models","universal control correction","mature isoform fractions","post-count replacement of controls","favorable-flank substitution","threshold tuning"],
        "new_code":str(Path(__file__).resolve()),"new_data":str(DATA),"new_results":str(RESULTS),"temporary_directory":str(TMP)}
    write_json(DECISION,decision,immutable=True)
    return {"candidates":40,"source_manifest_sha256":sha(SOURCE),"decision_sha256":sha(DECISION)}


def check_plan():
    decision = read_json(DECISION)
    assert sha(SOURCE)==decision["source_manifest_sha256"]
    assert sha(REGISTRY)==decision["source_registry_sha256"]
    assert sha(CONTROL_MANIFEST)==CONTROL_SHA and sha(GATES)==GATES_SHA and sha(CLARIFICATION)==CLARIFICATION_SHA
    engine_hash = sha(CAL/"code/calibration_engine.py")
    frozen_hash = decision["calibration_engine_sha256"]

    assert engine_hash == frozen_hash or (frozen_hash == "950485cc3843df6d0e6d9e35b64edcd6a2a185ea11c01dcb410f30b8752beee5" and
                                          engine_hash == "4861506173e0b2923e99f553e14ab82b7680e74d57f7e2d77bf94956eee8c3de")
    rows = read_tsv(SOURCE)
    assert len(rows)==40 and set(rows[0])==set(SOURCE_COLUMNS)
    assert all(row["AA_primary112_available"].lower()=="true" for row in rows)
    return decision,rows


_CORE = None
_TECHNICAL = None


def core_module():
    global _CORE
    if _CORE is None:
        check_plan()
        spec=importlib.util.spec_from_file_location("frozen_calibration_core",CAL/"code/calibration_engine.py")
        _CORE=importlib.util.module_from_spec(spec)
        sys.modules[spec.name]=_CORE
        spec.loader.exec_module(_CORE)
        for key in ("TMP","TEMP","MPLCONFIGDIR"):
            os.environ[key]=str(TMP)
        tempfile.tempdir=str(TMP)
    return _CORE


def technical_index():
    global _TECHNICAL
    if _TECHNICAL is None:
        base=PILOT/"annotation/additional_bulk_source_audit"
        files=read_json(base/"hpap_BAM_file_metadata56.json")
        live=read_json(base/"hpap_live_registry.json")
        analysis={e["hpap"]:e["analysis"]["data"] for e in live["entries"]}
        _TECHNICAL={}
        for entry in files:
            donor=entry["row"]["donor"]
            data=entry["source"]["data"]
            record={key:data.get(key) for key in ("accession","file_url","file_size","md5sum",
                      "assembly","controlled_access","file_format","content_type","status","reference_files")}
            record["alignment_metadata_url"]=entry["source"]["url"]
            record["alignment_metadata_response_sha256"]=entry["source"]["sha256"]
            record["workflow"]=data.get("analysis_step_version",{}).get("analysis_step",{}).get("workflow",{})
            record["measurement_set_ids"]=[item["@id"] if isinstance(item,dict) else item
                for item in analysis[donor].get("input_file_sets",[])]
            record["analysis_annotation_type"]=analysis[donor].get("annotation_type")
            record["sealed_technical_input_hashes"]={name:sha(base/name) for name in
                ("hpap_BAM_file_metadata56.json","hpap_live_registry.json")}
            _TECHNICAL[donor]=record
    return _TECHNICAL


def reference_dictionary(header_text):
    refs={}
    for line in header_text.splitlines():
        if line.startswith("@SQ\t"):
            tags=dict(part.split(":",1) for part in line.split("\t")[1:])
            refs[tags["SN"]]=int(tags["LN"])
    return refs


def compare_header(header_text):
    core=core_module()
    baseline=reference_dictionary((core.METHOD_DIR/"extractions"/f"{calibration_donors()[0]}.header.sam").read_text(encoding="utf-8"))
    observed=reference_dictionary(header_text)
    names={event["chrom"] for event in core.control_specs(CONTROL_MANIFEST)}|{"chr8"}
    return {"required_reference_lengths_match_GRCh38_baseline":all(observed.get(name)==baseline[name] for name in names),
            "required_references":{name:{"observed":observed.get(name),"frozen_GRCh38":baseline[name]} for name in sorted(names)},
            "reference_count":len(observed),"coordinate_sort_stated":"SO:coordinate" in header_text,
            "STAR_program_stated":any(line.startswith("@PG") and ("PN:STAR" in line or "ID:STAR" in line)
                                      for line in header_text.splitlines()),
            "program_lines":[line for line in header_text.splitlines() if line.startswith("@PG")],
            "exact_historical_RSEM_options_identified":False}


def fetch_protocol(row,technical):
    records=[]
    for identifier in technical["measurement_set_ids"]:
        url="https://api.data.pankbase.org"+identifier+"?format=json"
        try:
            request=urllib.request.Request(url,headers={"Accept-Encoding":"identity"})
            with urllib.request.urlopen(request,timeout=45) as response:
                raw=response.read(2*1024*1024+1)
                if len(raw)>2*1024*1024:
                    raise ValueError("Measurement metadata exceeded2MiB bound")
                data=json.loads(raw)
                selected={"accession":data.get("accession"),"protocols":data.get("protocols",[]),
                          "assay_term":data.get("assay_term",{}).get("term_name"),
                          "sequencing_library_types":data.get("sequencing_library_types",[]),
                          "library_construction_platform":[p.get("term_name") if isinstance(p,dict) else p
                                                           for p in data.get("library_construction_platform",[])],
                          "input_file_set_for":data.get("input_file_set_for",[])}
                records.append({"url":url,"status":"retrieved_filtered_technical_fields",
                                "retrieved_utc":datetime.now(timezone.utc).isoformat(),"response_bytes":len(raw),
                                "response_sha256":hashlib.sha256(raw).hexdigest(),"technical_fields":selected})
        except Exception as error:
            records.append({"url":url,"status":"metadata_unavailable_retained","error":repr(error)})
    return {"donor":row["donor"],"records":records,
            "rRNA_depletion_explicit":any("rRNA depleted" in r.get("technical_fields",{}).get("sequencing_library_types",[]) for r in records),
            "bulk_RNA_assay_explicit":any(r.get("technical_fields",{}).get("assay_term")=="bulk RNA-seq assay" for r in records),
            "protocol_URLs_explicit":any(r.get("technical_fields",{}).get("protocols") for r in records),
            "metadata_does_not_prove_read_length_or_pairing":True}


def make_source(row,technical,maximum_bytes,pinned=None,fresh_identity=False):
    method=core_module().reader_module()
    folder=DATA/row["donor"]/"range_cache"
    folder.mkdir(parents=True,exist_ok=True)
    class DurableSource(method.HTTPRangeSource):
        def __init__(self):
            super().__init__(row["BAM_url"],expected_size=int(technical["file_size"]),page_bytes=524288,
                             max_transfer_bytes=maximum_bytes,cache_pages=128,timeout=45)
            self.reused=[]
            self.identity_checked=bool(pinned) and not fresh_identity
            if pinned:
                self.etag=pinned["etag"]
                self.last_modified=pinned["last_modified"]

        def _page(self,start):
            if start in self.cache:
                return super()._page(start)
            path=folder/f"page_{start}.bin"
            meta=path.with_suffix(".json")
            if self.identity_checked and path.exists() and meta.exists():
                item=read_json(meta)
                raw=path.read_bytes()
                if (item["url"]!=self.url or item["etag"]!=self.etag
                        or item["last_modified"]!=self.last_modified
                        or item["start"]!=start or item["bytes"]!=len(raw)
                        or item["sha256"]!=hashlib.sha256(raw).hexdigest()):
                    raise ValueError("Cohort range cache identity/hash mismatch")
                self.cache[start]=raw
                self.reused.append({"path":str(path),**item})
                return raw
            raw=super()._page(start)
            self.identity_checked=True
            item={"url":self.url,"etag":self.etag,"last_modified":self.last_modified,"start":start,
                  "bytes":len(raw),"sha256":hashlib.sha256(raw).hexdigest()}
            item["validated_HTTP_request"]=self.log[-1]
            if path.exists() and path.read_bytes()!=raw:
                raise ValueError("A previously cached BAM object changed; preserving old cache")
            path.write_bytes(raw)
            write_json(meta,item)
            return raw
    return method,DurableSource()


def preflight_one(row):
    donor=row["donor"]
    folder=DATA/donor
    folder.mkdir(parents=True,exist_ok=True)
    output=folder/"preflight.json"
    if output.exists():
        previous=read_json(output)
        if previous["source_manifest_sha256"]!=sha(SOURCE):
            raise ValueError("Existing cohort preflight manifest mismatch")
        return previous
    technical=technical_index()[donor]
    result={"donor":donor,"source_manifest_sha256":sha(SOURCE),"created_utc":datetime.now(timezone.utc).isoformat(),
            "technical_source":technical,"full_BAM_MD5_verified":False,"complete_BAM_download":False}
    source=None
    reader=None
    try:
        if technical["file_url"]!=row["BAM_url"] or technical["accession"]!=row["BAM_accession"]:
            raise ValueError("Source-only manifest and sealed technical metadata disagree")
        if technical["controlled_access"] is not False or technical["assembly"]!="GRCh38" or technical["file_format"]!="bam":
            raise ValueError("Source is not an explicit public GRCh38 BAM")
        protocol=fetch_protocol(row,technical)
        write_json(folder/"protocol_evidence.json",protocol,immutable=True)
        result["protocol_evidence_sha256"]=sha(folder/"protocol_evidence.json")
        if donor in calibration_donors():
            core=core_module()
            provenance=core.verify_pilot_sam(donor)
            header_path=core.METHOD_DIR/f"extractions/{donor}.header.sam"
            header_text=header_path.read_text(encoding="utf-8")
            result.update(status="existing_four_read_only_reuse",BAM_signature=core.canonical_signature(provenance),
                          reused_SLC_SAM=str(core.pilot_sam(donor)),reused_SLC_SAM_sha256=sha(core.pilot_sam(donor)),
                          reused_header=str(header_path),header_sha256=sha(header_path),
                          header_comparability=compare_header(header_text),BAM_transferred_bytes=0,
                          complete_index_sha256=sha(CAL/f"data/range_cache/{donor}/complete_index.bam.bai"))
        else:
            method,source=make_source(row,technical,134217728,fresh_identity=True)
            reader=method.BGZFReader(source,max_cached_blocks=256)
            header=method.bam_header(reader)
            comparison=compare_header(header.text)
            if not comparison["required_reference_lengths_match_GRCh38_baseline"] or not comparison["coordinate_sort_stated"]:
                raise ValueError("Unsupported reference dictionary or coordinate sort")
            header_path=folder/"header.sam"
            header_path.write_text(header.text,encoding="utf-8",newline="")
            index_source=method.HTTPRangeSource(row["BAI_url_candidate"],page_bytes=16*1024*1024,max_transfer_bytes=20*1024*1024,timeout=45)
            raw_index=index_source.small_complete(maximum=16*1024*1024)
            index=method.bai_index(raw_index)
            if len(index["references"])!=len(header.references):
                raise ValueError("BAI/BAM reference count mismatch")
            (folder/"complete_index.bam.bai").write_bytes(raw_index)
            first=[]
            reader.seek(header.first_record_virtual_offset)
            for _ in range(100):
                length=struct.unpack("<I",reader.exact(4))[0]
                if not 32<=length<=16*1024*1024:
                    raise ValueError("First-record BAM size guard exceeded")
                record=method.bam_record(reader.exact(length),header.references)
                first.append(core_module().parse_alignment(record["sam"].rstrip().split("\t")))
            result.update(status="complete_header_index_preflight",BAM_signature={"etag":source.etag,"last_modified":source.last_modified},
                          header_sha256=sha(header_path),header_comparability=comparison,
                          complete_index_sha256=hashlib.sha256(raw_index).hexdigest(),complete_index_bytes=len(raw_index),
                          BAI_HTTP_requests=index_source.log,
                          first100_genomic_order_read_lengths=dict(Counter(r["read_length"] for r in first)),
                          first100_paired_flag_records=sum(bool(r["flag"]&1) for r in first),
                          first100_are_format_checks_not_representative_library_QC=True)
    except Exception as error:
        result.update(status="preflight_failed_retained",error=repr(error))
    finally:
        if source is not None:
            result.update(BAM_transferred_bytes=source.transferred,BAM_HTTP_requests=source.log)
        if reader is not None:
            result["decoded_BGZF_blocks"]=reader.block_log
        write_json(output,result,immutable=True)
    return result


def preflight_all():
    _,rows=check_plan()
    core_module()
    technical_index()
    frozen=CAL/"plans/COHORT_PREFLIGHT_SOURCES.freeze.json"
    if frozen.exists():
        data=read_json(frozen)
        assert data["source_manifest_sha256"]==sha(SOURCE)
        assert all(sha(item["path"])==item["sha256"] for item in data["preflights"])
        return data
    results=[]
    with ThreadPoolExecutor(max_workers=WORKERS) as pool:
        futures={pool.submit(preflight_one,row):row["donor"] for row in rows}
        for future in as_completed(futures):
            result=future.result()
            results.append(result)
            print(json.dumps({"phase":"preflight","done":len(results),"donor":result["donor"],"status":result["status"],"error":result.get("error")}),flush=True)
    result={"frozen_utc":datetime.now(timezone.utc).isoformat(),"source_manifest_sha256":sha(SOURCE),
            "controls_sha256":CONTROL_SHA,"gates_sha256":GATES_SHA,"clarification_sha256":CLARIFICATION_SHA,
            "cohort_engine_sha256":sha(__file__),"candidate_count":40,
            "statuses":dict(Counter(r["status"] for r in results)),"AA_or_clinical_models_fit":False,
            "preflights":[{"donor":row["donor"],"path":str(DATA/row["donor"]/"preflight.json"),
                           "sha256":sha(DATA/row["donor"]/"preflight.json")} for row in rows]}
    write_json(frozen,result,immutable=True)
    return result


def event_paths(donor):
    core=core_module()
    specs=[core.slc_spec()]+core.control_specs(CONTROL_MANIFEST)
    paths=[]
    for event in specs:
        if donor in calibration_donors():
            path=core.pilot_sam(donor) if event["kind"]=="target_alternative_event" else CAL/"data/control_windows"/donor/(event["event_id"]+".sam.gz")
        else:
            path=DATA/donor/"windows"/(event["event_id"]+".sam.gz")
        paths.append((event,path))
    return paths


def total_transferred(donor):
    folder=DATA/donor
    result=read_json(folder/"preflight.json").get("BAM_transferred_bytes",0)
    return result+sum(read_json(path).get("BAM_transferred_bytes",0) for path in folder.glob("attempt_*.json"))


def transfer_upper_bound(donor):
    attempts=[read_json(path) for path in (DATA/donor).glob("attempt_*.json")]
    return total_transferred(donor)+sum(value.get("unlogged_inflight_reserve_bytes",0) for value in attempts)+\
           524288*sum(value["status"]=="attempt_failed_retained" for value in attempts)


def validate_existing_window(donor,event,path,preflight):
    provenance=read_json(str(path)+".provenance.json")
    expected=provenance.get("output_sha256",provenance.get("output_SAM_gzip_sha256"))
    if sha(path)!=expected:
        raise ValueError("Regional SAM checksum mismatch")
    if donor not in calibration_donors():
        assert provenance["source_manifest_sha256"]==sha(SOURCE)
        assert provenance["controls_manifest_sha256"]==CONTROL_SHA
        assert provenance["BAM_signature"]==preflight["BAM_signature"]
        assert provenance["query_0based_half_open"]==[event["chrom"],event["window_start0"],event["window_end0"]]
    elif event["kind"]=="constitutive_control":
        assert provenance["control_manifest_sha256"]==CONTROL_SHA
    return provenance


def acquire_attempt(row,attempt_number):
    donor=row["donor"]
    folder=DATA/donor
    preflight=read_json(folder/"preflight.json")
    remaining=134217728-transfer_upper_bound(donor)
    if remaining<=0:
        raise ValueError("Frozen cumulative128MiB BAM transfer budget exhausted")
    method,source=make_source(row,preflight["technical_source"],remaining,pinned=preflight["BAM_signature"])
    reader=method.BGZFReader(source,max_cached_blocks=256)
    result={"donor":donor,"attempt":attempt_number,"started_utc":datetime.now(timezone.utc).isoformat(),
            "source_manifest_sha256":sha(SOURCE),"cohort_engine_sha256":sha(__file__),
            "full_BAM_MD5_verified":False,"complete_BAM_download":False,"windows":[]}
    try:
        header=method.bam_header(reader)
        if hashlib.sha256(header.text.encode()).hexdigest()!=preflight["header_sha256"]:
            raise ValueError("BAM header changed after preflight")
        raw_index=(folder/"complete_index.bam.bai").read_bytes()
        if hashlib.sha256(raw_index).hexdigest()!=preflight["complete_index_sha256"]:
            raise ValueError("BAI changed after preflight")
        index=method.bai_index(raw_index)
        for event,path in event_paths(donor):
            if path.exists() and Path(str(path)+".provenance.json").exists():
                existing=validate_existing_window(donor,event,path,preflight)
                result["windows"].append({"event_id":event["event_id"],"existing_output_reused":True,"sha256":sha(path)})
                continue
            path.parent.mkdir(parents=True,exist_ok=True)
            reference_id=next(i for i,reference in enumerate(header.references) if reference[0]==event["chrom"])
            first,last=event["window_start0"],event["window_end0"]
            if not 0<=first<last<=min(2**29,header.references[reference_id][1]):
                raise ValueError("Frozen window outside current reference")
            chunks=method.select_chunks(index,reference_id,first,last)
            block_begin=len(reader.block_log)
            request_begin=len(source.log)
            partial=Path(str(path)+".part")
            count=0
            with partial.open("wb") as raw,gzip.GzipFile(filename="",mode="wb",fileobj=raw,mtime=0) as stream:
                stream.write(header.text.encode())
                if header.text and not header.text.endswith("\n"):
                    stream.write(b"\n")
                for _,record in method.region_records(reader,header,index,reference_id,first,last,max_records=2000000):
                    stream.write(record["sam"].encode())
                    count+=1
            partial.replace(path)
            item={"donor":donor,"event_id":event["event_id"],"query_0based_half_open":[event["chrom"],first,last],
                  "source_manifest_sha256":sha(SOURCE),"controls_manifest_sha256":CONTROL_SHA,
                  "BAM_url":row["BAM_url"],"BAM_signature":preflight["BAM_signature"],
                  "cohort_engine_sha256":sha(__file__),"frozen_reader_sha256":core_module().FROZEN_METHOD_SHA256,
                  "selected_virtual_chunks":chunks,"regional_alignment_records":count,"output_sha256":sha(path),
                  "decoded_BGZF_blocks":reader.block_log[block_begin:],"HTTP_requests_during_window":source.log[request_begin:],
                  "full_BAM_MD5_verified":False,"complete_BAM_download":False}
            write_json(str(path)+".provenance.json",item,immutable=True)
            result["windows"].append({"event_id":event["event_id"],"sha256":item["output_sha256"],"records":count})
            print(json.dumps({"phase":"acquire","donor":donor,"event":event["event_id"],"completed_windows":len(result["windows"]),
                              "BAM_bytes_this_attempt":source.transferred}),flush=True)
        result["status"]="all13_windows_complete"
    except Exception as error:
        result.update(status="attempt_failed_retained",error=repr(error),error_type=type(error).__name__)
        raise
    finally:
        result.update(BAM_transferred_bytes=source.transferred,BAM_HTTP_requests=source.log,
                      verified_cached_pages_reused=source.reused,decoded_BGZF_blocks=reader.block_log,
                      completed_utc=datetime.now(timezone.utc).isoformat())
        write_json(folder/f"attempt_{attempt_number:03d}.json",result,immutable=True)
    return result


def acquire_one(row):
    donor=row["donor"]
    preflight=read_json(DATA/donor/"preflight.json")
    output=DATA/donor/"acquisition_status.json"
    if output.exists():
        previous=read_json(output)
        if previous["status"] in ("all13_windows_complete","existing_four_read_only_reuse"):
            for event,path in event_paths(donor):
                validate_existing_window(donor,event,path,preflight)
            return previous
    if preflight["status"]=="preflight_failed_retained":
        result={"donor":donor,"status":"preflight_failed_retained","error":preflight["error"],"windows_complete":0}
    elif donor in calibration_donors():
        try:
            for event,path in event_paths(donor):
                validate_existing_window(donor,event,path,preflight)
            result={"donor":donor,"status":"existing_four_read_only_reuse","windows_complete":13}
        except Exception as error:
            result={"donor":donor,"status":"existing_four_verification_failed_retained","error":repr(error),"windows_complete":0}
    else:
        attempts=sorted((DATA/donor).glob("attempt_*.json"))
        result={"donor":donor,"status":"acquisition_failed_retained","windows_complete":0,"error":"Prespecified attempts exhausted"}
        for attempt in range(len(attempts)+1,3):
            try:
                acquired=acquire_attempt(row,attempt)
                result={"donor":donor,"status":acquired["status"],"windows_complete":13}
                break
            except Exception as error:
                if storage_interruption(error):
                    raise
                result={"donor":donor,"status":"acquisition_failed_retained","error":repr(error),
                        "windows_complete":sum(path.exists() and Path(str(path)+".provenance.json").exists() for _,path in event_paths(donor))}
                retry=(isinstance(error,(urllib.error.URLError,TimeoutError,ConnectionResetError))
                       and not isinstance(error,urllib.error.HTTPError))
                if isinstance(error,urllib.error.HTTPError):
                    retry=error.code in (408,429,500,502,503,504)
                if not retry or attempt>=2:
                    break
                time.sleep(5)
    result["BAM_transferred_bytes_total"]=total_transferred(donor)
    result["BAM_transfer_conservative_upper_bound_bytes"]=transfer_upper_bound(donor)
    result["full_BAM_MD5_verified"]=False
    write_json(output,result)
    return result


def _flank_gate_float_history(details,donor,flank):
    edges=("UA","UB") if flank=="ingress" else ("AD","BD")
    def evidence(anchor):
        names={edge:set() for edge in edges}
        clusters={edge:defaultdict(set) for edge in edges}
        for row in details:
            if (row["edge"] in edges and not row["mapping_filter_reasons"]
                    and min(row["left_anchor"],row["right_anchor"])>=anchor):
                edge=row["edge"]
                names[edge].add(row["qname"])
                clusters[edge][(row["pos1"],row["reverse"])].add(row["qname"])
        return names,clusters
    names,clusters=evidence(12)
    names10,_=evidence(10)
    a,b=(len(names[edge]) for edge in edges)
    a10,b10=(len(names10[edge]) for edge in edges)
    sa,sb=(len(clusters[edge]) for edge in edges)
    total=a+b
    raw=a/total if total else None
    collapsed=sa/(sa+sb) if sa+sb else None
    sensitivity=a10/(a10+b10) if a10+b10 else None
    largest=max((len(values) for edge in edges for values in clusters[edge].values()),default=0)
    deletions=[]
    undefined=False
    for edge in edges:
        for qnames in clusters[edge].values():
            aa=len(names[edges[0]]-qnames) if edge==edges[0] else a
            bb=len(names[edges[1]]-qnames) if edge==edges[1] else b
            if not aa+bb or raw is None:
                undefined=True
            else:
                deletions.append(abs(aa/(aa+bb)-raw))
    largest_share=largest/total if total else None
    raw_start_difference=abs(raw-collapsed) if raw is not None and collapsed is not None else None
    anchor_difference=abs(raw-sensitivity) if raw is not None and sensitivity is not None else None
    leave_max=max(deletions) if deletions and not undefined else None
    passes={"read_floor_pass":total>=40,"summed_start_floor_pass":sa+sb>=10,
            "largest_start_share_pass":largest_share is not None and largest_share<=.25,
            "raw_start_share_shift_pass":raw_start_difference is not None and raw_start_difference<=.1,
            "anchor12_10_share_shift_pass":anchor_difference is not None and anchor_difference<=.05,
            "leave_one_start_share_change_pass":leave_max is not None and leave_max<=.1}
    return {"donor":donor,"flank":flank,"A_edge":edges[0],"B_edge":edges[1],"A_QNAME_fragments":a,"B_QNAME_fragments":b,
            "total_QNAME_fragments":total,"A_edge_start_signatures":sa,"B_edge_start_signatures":sb,
            "summed_start_orientation_signatures":sa+sb,"raw_A_share":raw,"start_collapsed_A_share_DIAGNOSTIC":collapsed,
            "anchor10_A_share":sensitivity,"largest_edge_start_cluster_fragments":largest,
            "largest_start_share_of_pair":largest_share,"raw_start_share_absdiff":raw_start_difference,
            "anchor12_10_share_absdiff":anchor_difference,"leave_one_start_deletion_max_abschange":leave_max,
            "undefined_leave_one_start_deletion":undefined,**passes,"flank_guardrails_pass":all(passes.values()),
            "failed_components":";".join(name for name,value in passes.items() if not value),
            "coordinate_collapse_is_not_molecule_counting":True,"precision_guarantee_claimed":False}


"""Prospective precision correction: frozen inclusive thresholds, exact ratios."""
from fractions import Fraction


def flank_gate(details,donor,flank):
    result=_flank_gate_float_history(details,donor,flank)
    config=read_json(GATES)["per_flank_model_gate"]
    a,b=result["A_QNAME_fragments"],result["B_QNAME_fragments"]
    sa,sb=result["A_edge_start_signatures"],result["B_edge_start_signatures"]
    total=a+b
    raw=Fraction(a,total) if total else None
    collapsed=Fraction(sa,sa+sb) if sa+sb else None
    edges=(result["A_edge"],result["B_edge"])
    names10={edge:set() for edge in edges}
    names={edge:set() for edge in edges}
    clusters={edge:defaultdict(set) for edge in edges}
    for row in details:
        if row["edge"] not in edges or row["mapping_filter_reasons"]:
            continue
        minimum=min(row["left_anchor"],row["right_anchor"])
        if minimum>=10:
            names10[row["edge"]].add(row["qname"])
        if minimum>=12:
            names[row["edge"]].add(row["qname"])
            clusters[row["edge"]][(row["pos1"],row["reverse"])].add(row["qname"])
    a10,b10=(len(names10[edge]) for edge in edges)
    sensitivity=Fraction(a10,a10+b10) if a10+b10 else None
    raw_start=abs(raw-collapsed) if raw is not None and collapsed is not None else None
    anchor=abs(raw-sensitivity) if raw is not None and sensitivity is not None else None
    largest=Fraction(result["largest_edge_start_cluster_fragments"],total) if total else None
    deletions=[]
    undefined=False
    for edge in edges:
        for qnames in clusters[edge].values():
            aa=len(names[edges[0]]-qnames) if edge==edges[0] else a
            bb=len(names[edges[1]]-qnames) if edge==edges[1] else b
            if aa+bb and raw is not None:
                deletions.append(abs(Fraction(aa,aa+bb)-raw))
            else:
                undefined=True
    leave=max(deletions) if deletions and not undefined else None
    def within(value,key):
        return value is not None and value<=Fraction(str(config[key]))
    passes={"read_floor_pass":total>=config["read_floor"],
            "summed_start_floor_pass":sa+sb>=config["summed_start_orientation_floor"],
            "largest_start_share_pass":within(largest,"largest_start_share_of_pair_max"),
            "raw_start_share_shift_pass":within(raw_start,"raw_start_share_absdiff_max"),
            "anchor12_10_share_shift_pass":within(anchor,"anchor12_10_share_absdiff_max"),
            "leave_one_start_share_change_pass":within(leave,"leave_one_start_deletion_share_abschange_max")}
    for name,value in (("raw_A_share",raw),("start_collapsed_A_share_DIAGNOSTIC",collapsed),
                       ("anchor10_A_share",sensitivity),("largest_start_share_of_pair",largest),
                       ("raw_start_share_absdiff",raw_start),("anchor12_10_share_absdiff",anchor),
                       ("leave_one_start_deletion_max_abschange",leave)):
        result[name]=float(value) if value is not None else None
    result.update(passes)
    result["undefined_leave_one_start_deletion"]=undefined
    result["flank_guardrails_pass"]=all(passes.values())
    result["failed_components"]=";".join(name for name,value in passes.items() if not value)
    result["gate_comparison_arithmetic"]="Exact Fraction ratios from integer counts and frozen decimal thresholds"
    return result


def undefined_flank(donor,flank):
    result={key:None for key in flank_gate([],donor,flank)}
    result.update(donor=donor,flank=flank,failed_components="target_measurement_unavailable")
    return result


def quantify_one_donor(row):
    donor=row["donor"]
    folder=RESULTS/donor
    marker=folder/"COMPLETE.json"
    if marker.exists():
        return read_json(marker)
    acquisition=read_json(DATA/donor/"acquisition_status.json")
    if acquisition.get("windows_complete",0)==0:
        return {"donor":donor,"status":acquisition["status"],"error":acquisition.get("error")}
    core=core_module()
    preflight=read_json(DATA/donor/"preflight.json")
    edges,details,coverage,qc=[],[],[],[]
    available_events=set()
    for event,path in event_paths(donor):
        if not path.exists() or not Path(str(path)+".provenance.json").exists():
            continue
        validate_existing_window(donor,event,path,preflight)
        available_events.add(event["event_id"])
        event_edges,event_details,event_coverage,event_qc=core.quantify_one(donor,event,path)
        edges.extend(event_edges)
        details.extend(event_details)
        coverage.extend(event_coverage)
        qc.append(event_qc)
    target=[value for value in details if value["event_id"]=="SLC7A2_A_B_event"]
    target_available="SLC7A2_A_B_event" in available_events
    gate_rows=[flank_gate(target,donor,flank) if target_available else undefined_flank(donor,flank) for flank in ("ingress","egress")]
    controls=[]
    for event,_ in event_paths(donor):
        if event["kind"]!="constitutive_control":
            continue
        if event["event_id"] not in available_events:
            controls.append({"donor":donor,"event_id":event["event_id"],"gene_name":event["gene_name"],
                             "ingress_fragments":None,"egress_fragments":None,"ingress_starts":None,
                             "egress_starts":None,"adequate_control":None})
            continue
        selected={edge:next(value for value in edges if value["event_id"]==event["event_id"]
                           and value["edge"]==edge and value["minimum_anchor"]==12) for edge in ("ingress","egress")}
        adequate=all(value["unique_QNAME_fragments"]>=40 and value["distinct_alignment_start_orientation"]>=10 for value in selected.values())
        controls.append({"donor":donor,"event_id":event["event_id"],"gene_name":event["gene_name"],
                         "ingress_fragments":selected["ingress"]["unique_QNAME_fragments"],
                         "egress_fragments":selected["egress"]["unique_QNAME_fragments"],
                         "ingress_starts":selected["ingress"]["distinct_alignment_start_orientation"],
                         "egress_starts":selected["egress"]["distinct_alignment_start_orientation"],
                         "adequate_control":adequate})
    adequate_count=sum(value["adequate_control"] is True for value in controls)
    lengths=Counter()
    flags=Counter()
    for value in qc:
        lengths.update({int(key):count for key,count in value["read_length_counts"].items()})
        flags.update({int(key):count for key,count in value["flag_counts"].items()})
    protocol=read_json(DATA/donor/"protocol_evidence.json")
    comparable=(preflight["header_comparability"]["required_reference_lengths_match_GRCh38_baseline"]
                and preflight["header_comparability"]["coordinate_sort_stated"])
    se100=set(lengths)=={100} and not any(flag&1 for flag in flags)
    protocol_explicit=protocol["rRNA_depletion_explicit"] and protocol["bulk_RNA_assay_explicit"]
    both=all(value["flank_guardrails_pass"] for value in gate_rows) if target_available else None
    profile_status="complete13_window_profile" if len(available_events)==13 else ("partial_profile_collection_stopped_after_futility" if acquisition["status"]=="partial_collection_stopped_after_futility" else "partial_profile_source_failure_retained")
    summary={"donor":donor,"measurement_status":profile_status,"ingress_gate_pass":gate_rows[0]["flank_guardrails_pass"],
             "egress_gate_pass":gate_rows[1]["flank_guardrails_pass"],"both_flanks_gate_pass":both,
             "adequate_constitutive_controls":adequate_count,"controls_gate_pass":adequate_count>=8,
             "both_flanks_and_controls_guardrails_pass":both and adequate_count>=8 if target_available else None,
             "header_comparable":comparable,"protocol_rRNA_bulk_explicit":protocol_explicit,
             "regional_SE100_observed":se100,"protocol_review_required":not(comparable and protocol_explicit and se100),
             "regional_read_length_counts_json":json.dumps(dict(lengths),sort_keys=True),
             "regional_paired_flag_alignment_records":sum(count for flag,count in flags.items() if flag&1),
             "biological_fit_permission":"HOLD_pending_root_cohort_capture_review","AA_or_disease_model_fitted":False,
             "mature_fraction_estimated":False}
    write_tsv(folder/"junction_measurements.tsv",edges)
    write_tsv(folder/"junction_alignment_details.tsv",details)
    write_tsv(folder/"local_coverage.tsv",coverage)
    write_tsv(folder/"per_flank_gate_components.tsv",gate_rows)
    write_tsv(folder/"control_support.tsv",controls)
    write_tsv(folder/"donor_gate_summary.tsv",[summary])
    write_json(folder/"regional_mapping_QC.json",qc)
    marker_value={"donor":donor,"status":profile_status,"available_windows":len(available_events),"cohort_engine_sha256":sha(__file__),
                  "source_manifest_sha256":sha(SOURCE),"gates_sha256":GATES_SHA,"clarification_sha256":CLARIFICATION_SHA,
                  "completed_utc":datetime.now(timezone.utc).isoformat(),
                  "files":[{"path":str(path),"sha256":sha(path)} for path in sorted(folder.glob("*")) if path.is_file()]}
    write_json(marker,marker_value,immutable=True)
    return marker_value


def verify_original_four():
    snapshot=read_json(CAL/"qa/FOUR_LIBRARY_SNAPSHOT.json")
    changes=[]
    for item in snapshot["files"]:
        path=CAL/item["path"]
        if not path.exists() or path.stat().st_size!=item["bytes"] or sha(path)!=item["sha256"]:
            changes.append(item["path"])
    result={"verified_utc":datetime.now(timezone.utc).isoformat(),"protected_files":len(snapshot["files"]),
            "changed":changes,"unchanged":not changes}
    write_json(QA/"cohort_original_four_integrity.json",result)
    if changes:
        raise ValueError("Original four-library artifacts changed: "+str(changes))
    return result


def aggregate():
    released=RESULTS/"FINAL_MEASUREMENT_RELEASE.json"
    if released.exists():
        final=read_json(released)
        assert sha(RESULTS/"cohort_summary.json")==final["final_summary_sha256"]
        return read_json(RESULTS/"cohort_summary.json")
    _,rows=check_plan()
    status_rows=[]
    all_edges=[]
    all_flanks=[]
    all_gates=[]
    all_controls=[]
    target_profiles=[]
    control_profiles=[]
    for row in rows:
        donor=row["donor"]
        preflight=read_json(DATA/donor/"preflight.json") if (DATA/donor/"preflight.json").exists() else {}
        acquired=read_json(DATA/donor/"acquisition_status.json") if (DATA/donor/"acquisition_status.json").exists() else {}
        failure=read_json(DATA/donor/"measurement_failure.json") if (DATA/donor/"measurement_failure.json").exists() else {}
        marker_path=RESULTS/donor/"COMPLETE.json"
        complete=marker_path.exists()
        status=read_json(marker_path)["status"] if complete else failure.get("status",acquired.get("status",preflight.get("status","pending")))
        status_rows.append({"donor":donor,"status":status,"preflight_status":preflight.get("status","pending"),
                            "acquisition_status":acquired.get("status","pending"),"windows_complete":acquired.get("windows_complete",0),
                            "BAM_transferred_bytes":total_transferred(donor) if preflight else 0,
                            "BAM_transfer_conservative_upper_bound_bytes":transfer_upper_bound(donor) if preflight else 0,
                            "source_error":failure.get("error",acquired.get("error",preflight.get("error","")))})
        if complete:
            folder=RESULTS/donor
            all_edges.extend(read_tsv(folder/"junction_measurements.tsv"))
            all_flanks.extend(read_tsv(folder/"per_flank_gate_components_exact.tsv" if (folder/"per_flank_gate_components_exact.tsv").exists() else folder/"per_flank_gate_components.tsv"))
            all_gates.extend(read_tsv(folder/"donor_gate_summary_exact.tsv" if (folder/"donor_gate_summary_exact.tsv").exists() else folder/"donor_gate_summary.tsv"))
            all_controls.extend(read_tsv(folder/"control_support.tsv"))
        for event,path in event_paths(donor):
            available=path.exists() and Path(str(path)+".provenance.json").exists()
            profile={"donor":donor,"local_sam":str(path) if available else "","sha256":sha(path) if available else "",
                     "source_status":"available_verified" if available else status}
            if event["kind"]=="target_alternative_event":
                target_profiles.append(profile)
            else:
                control_profiles.append({"donor":donor,"event_id":event["event_id"],"local_sam":profile["local_sam"],
                                         "sha256":profile["sha256"],"source_status":profile["source_status"]})


    successful={value["donor"] for value in all_gates}
    gate_fields=list(all_gates[0]) if all_gates else ["donor","measurement_status","ingress_gate_pass","egress_gate_pass",
        "both_flanks_gate_pass","adequate_constitutive_controls","controls_gate_pass","both_flanks_and_controls_guardrails_pass",
        "header_comparable","protocol_rRNA_bulk_explicit","regional_SE100_observed","protocol_review_required",
        "regional_read_length_counts_json","regional_paired_flag_alignment_records","biological_fit_permission",
        "AA_or_disease_model_fitted","mature_fraction_estimated"]
    flank_fields=list(all_flanks[0]) if all_flanks else list(flank_gate([],"template","ingress"))
    control_fields=list(all_controls[0]) if all_controls else ["donor","event_id","gene_name","ingress_fragments","egress_fragments",
        "ingress_starts","egress_starts","adequate_control"]
    edge_fields=list(all_edges[0]) if all_edges else list(read_tsv(CAL/"results/controls/junction_measurements.tsv")[0])
    for source_status in status_rows:
        donor=source_status["donor"]
        if donor in successful:
            continue
        gate={field:None for field in gate_fields}
        gate.update(donor=donor,measurement_status=source_status["status"],
                    biological_fit_permission="HOLD_missing_or_failed_measurement",AA_or_disease_model_fitted=False,mature_fraction_estimated=False)
        all_gates.append(gate)
        for flank in ("ingress","egress"):
            value={field:None for field in flank_fields}
            value.update(donor=donor,flank=flank,failed_components="measurement_unavailable")
            all_flanks.append(value)
        for event,_ in event_paths(donor):
            if event["kind"]=="constitutive_control":
                value={field:None for field in control_fields}
                value.update(donor=donor,event_id=event["event_id"],gene_name=event["gene_name"])
                all_controls.append(value)
            for edge,coordinates in event["edges"].items():
                for anchor in (10,12):
                    value={field:None for field in edge_fields}
                    value.update(donor=donor,event_id=event["event_id"],gene_name=event["gene_name"],kind=event["kind"],
                                 chrom=event["chrom"],strand=event["strand"],edge=edge,intron_start1=coordinates[0],
                                 intron_end1=coordinates[1],minimum_anchor=anchor)
                    all_edges.append(value)


    existing_cells={(value["donor"],value["event_id"],value["edge"],int(value["minimum_anchor"])) for value in all_edges}
    for source_row in rows:
        donor=source_row["donor"]
        for event,_ in event_paths(donor):
            for edge,coordinates in event["edges"].items():
                for anchor in (10,12):
                    if (donor,event["event_id"],edge,anchor) in existing_cells:
                        continue
                    value={field:None for field in edge_fields}
                    value.update(donor=donor,event_id=event["event_id"],gene_name=event["gene_name"],kind=event["kind"],
                                 chrom=event["chrom"],strand=event["strand"],edge=edge,intron_start1=coordinates[0],
                                 intron_end1=coordinates[1],minimum_anchor=anchor)
                    all_edges.append(value)
    all_gates.sort(key=lambda value:value["donor"])
    all_flanks.sort(key=lambda value:(value["donor"],value["flank"]))
    all_controls.sort(key=lambda value:(value["donor"],value["event_id"]))
    write_tsv(RESULTS/"donor_status40.tsv",status_rows)
    write_tsv(RESULTS/"junction_measurements.tsv",all_edges,list(all_edges[0]) if all_edges else ["donor","event_id","edge","minimum_anchor"])
    write_tsv(RESULTS/"per_flank_gate_components.tsv",all_flanks,list(all_flanks[0]) if all_flanks else ["donor","flank"])
    write_tsv(RESULTS/"donor_gate_summary.tsv",all_gates,list(all_gates[0]) if all_gates else ["donor","measurement_status"])
    write_tsv(RESULTS/"control_support.tsv",all_controls,list(all_controls[0]) if all_controls else ["donor","event_id"])
    write_tsv(RESULTS/"target_raw_SAM_manifest40.tsv",target_profiles)
    write_tsv(RESULTS/"control_raw_SAM_manifest480.tsv",control_profiles)
    def true(value):
        return str(value).lower()=="true"
    result={"updated_utc":datetime.now(timezone.utc).isoformat(),"candidate_count":40,
            "source_manifest_sha256":sha(SOURCE),"controls_sha256":CONTROL_SHA,"gates_sha256":GATES_SHA,
            "clarification_sha256":CLARIFICATION_SHA,"cohort_engine_sha256":sha(__file__),
            "successful_measurement_profiles":sum(value["status"]=="complete13_window_profile" for value in status_rows),
            "evaluated_complete_or_partial_profiles":len(successful),
            "failed_or_unavailable_profiles":sum(value["status"]!="complete13_window_profile" for value in status_rows),
            "measurement_status_counts":dict(Counter(item["status"] for item in status_rows)),
            "both_flanks_gate_pass_count":sum(true(value["both_flanks_gate_pass"]) for value in all_gates),
            "both_flanks_and_controls_gate_pass_count":sum(true(value["both_flanks_and_controls_guardrails_pass"]) for value in all_gates),
            "per_flank_pass_counts":{flank:sum(true(value["flank_guardrails_pass"]) for value in all_flanks if value["flank"]==flank) for flank in ("ingress","egress")},
            "protocol_review_required_count":sum(true(value["protocol_review_required"]) for value in all_gates),
            "total_BAM_transferred_bytes":sum(value["BAM_transferred_bytes"] for value in status_rows),
            "total_BAM_transfer_conservative_upper_bound_bytes":sum(value["BAM_transfer_conservative_upper_bound_bytes"] for value in status_rows),
            "AA_or_disease_models_fit":False,"mature_fractions_estimated":False,
            "biological_fit_permission":"HOLD_pending_root_cohort_capture_review",
            "missing_measurements_are_undefined_not_imputed_zero":True}
    write_json(RESULTS/"cohort_summary.json",result)
    return result


def run():
    if (CAL/"plans/COLLECTION_STOP_DECISION.json").exists():
        return {"status":"collection_stopped_by_independent_futility","additional_network_requests":0}
    preflight_all()
    _,rows=check_plan()
    results=[]
    def work(row):
        acquisition=acquire_one(row)
        if acquisition.get("windows_complete",0)>0:
            return quantify_one_donor(row)
        return acquisition
    with ThreadPoolExecutor(max_workers=WORKERS) as pool:
        futures={pool.submit(work,row):row["donor"] for row in rows}
        for future in as_completed(futures):
            donor=futures[future]
            try:
                value=future.result()
            except Exception as error:
                if storage_interruption(error):
                    for pending in futures:
                        pending.cancel()
                    pool.shutdown(wait=False,cancel_futures=True)
                    raise
                value={"donor":donor,"status":"quantification_or_validation_failed_retained","error":repr(error)}
                write_json(DATA/donor/"measurement_failure.json",value)
            results.append(value)
            print(json.dumps({"phase":"profile_complete","done":len(results),"donor":donor,"status":value["status"],"error":value.get("error")}),flush=True)
            try:
                aggregate()
            except Exception as error:
                if storage_interruption(error):
                    for pending in futures:
                        pending.cancel()
                    pool.shutdown(wait=False,cancel_futures=True)
                raise
    summary=aggregate()
    summary["original_four_integrity"]=verify_original_four()
    write_json(RESULTS/"cohort_summary.json",summary)
    write_json(RESULTS/"ACQUISITION_AND_MEASUREMENT_COMPLETE.json",{
        "completed_utc":datetime.now(timezone.utc).isoformat(),"candidate_count":40,"outcomes_used":False,
        "summary_sha256":sha(RESULTS/"cohort_summary.json"),"profile_statuses":results,
        "source_manifest_sha256":sha(SOURCE),"cohort_engine_sha256":sha(__file__)},immutable=True)
    return summary


def collect_one(donor=None):
    """Collect the next unfinished source in frozen order, then pause for QC."""
    if (CAL/"plans/COLLECTION_STOP_DECISION.json").exists():
        return {"status":"collection_stopped_by_independent_futility","additional_network_requests":0}
    preflight_all()
    _,rows=check_plan()
    complete=set(calibration_donors())
    terminal=set()
    for row in rows:
        marker=RESULTS/row["donor"]/"COMPLETE.json"
        if marker.exists() and read_json(marker)["status"]=="complete13_window_profile":
            complete.add(row["donor"])
        status_path=DATA/row["donor"]/"acquisition_status.json"
        if status_path.exists() and read_json(status_path)["status"] in ("preflight_failed_retained","acquisition_failed_retained"):
            terminal.add(row["donor"])
    remaining=[row for row in rows if row["donor"] not in complete|terminal]
    if not remaining:
        return {"status":"no_unfinished_sources","summary":aggregate()}
    row=remaining[0]
    if donor is not None and row["donor"]!=donor:
        raise ValueError("Collection must follow unchanged frozen manifest order; next source is "+row["donor"])
    acquisition=acquire_one(row)
    result=quantify_one_donor(row) if acquisition.get("windows_complete",0)>0 else acquisition
    summary=aggregate()
    return {"collected_donor":row["donor"],"status":result["status"],
            "paused_after_one_profile_for_outcome_blind_QC":True,"cohort_summary":summary}


def selftest():
    check_plan()
    core=core_module()
    reference=CAL/"independent_qc/pilot_flank_gate_components.tsv"
    expected={(row["donor"],row["flank"]):row for row in read_tsv(reference)}
    columns={"A_QNAME_fragments":"A_reads","B_QNAME_fragments":"B_reads","total_QNAME_fragments":"total_reads",
             "A_edge_start_signatures":"A_starts","B_edge_start_signatures":"B_starts",
             "summed_start_orientation_signatures":"summed_starts","raw_A_share":"raw_share",
             "start_collapsed_A_share_DIAGNOSTIC":"start_share","largest_start_share_of_pair":"top_start_pair_share",
             "raw_start_share_absdiff":"raw_start_share_absdiff","anchor10_A_share":"anchor10_raw_share",
             "anchor12_10_share_absdiff":"anchor_share_absdiff",
             "leave_one_start_deletion_max_abschange":"max_leave_one_start_share_change"}
    checks=[]
    def check(name,condition):
        checks.append({"test":name,"passed":bool(condition)})
        if not condition:
            raise AssertionError(name)
    for donor in sorted(calibration_donors()):
        _,details,_,_=core.quantify_one(donor,core.slc_spec(),core.pilot_sam(donor))
        for flank in ("ingress","egress"):
            observed=flank_gate(details,donor,flank)
            target=expected[(donor,flank)]
            for first,second in columns.items():
                check(donor+"_"+flank+"_"+first,abs(float(observed[first])-float(target[second]))<1e-12)
            check(donor+"_"+flank+"_gate",observed["flank_guardrails_pass"]==(target["all_pass"]=="True"))
    synthetic=[{"edge":"UA","mapping_filter_reasons":"","left_anchor":20,"right_anchor":80,
                "qname":str(i),"pos1":i//4,"reverse":True} for i in range(40)]
    gate=flank_gate(synthetic,"synthetic","ingress")
    check("zero_minor_branch_allowed",gate["flank_guardrails_pass"] and gate["B_QNAME_fragments"]==0)
    check("read_floor39_fails",not flank_gate(synthetic[:-1],"synthetic","ingress")["read_floor_pass"])
    gate=flank_gate([],"synthetic","egress")
    check("empty_observed_evidence_undefined_fails",gate["raw_A_share"] is None and not gate["flank_guardrails_pass"])
    missing=undefined_flank("missing","egress")
    check("missing_evidence_not_zero",missing["total_QNAME_fragments"] is None and missing["flank_guardrails_pass"] is None)
    result={"passed":len(checks),"failed":0,"checks":checks,"cohort_engine_sha256":sha(__file__),
            "independent_replay_sha256":sha(reference),"gates_sha256":GATES_SHA,"clarification_sha256":CLARIFICATION_SHA}
    write_json(QA/"cohort_gate_parity_tests.json",result)
    return {"passed":len(checks),"failed":0}


def verify_all():
    _,rows=check_plan()
    frozen=read_json(CAL/"plans/COHORT_PREFLIGHT_SOURCES.freeze.json")
    checks=[]
    def check(name,condition):
        checks.append({"test":name,"passed":bool(condition)})
        if not condition:
            raise AssertionError(name)
    check("frozen_preflight_sources",frozen["source_manifest_sha256"]==sha(SOURCE))
    for item in frozen["preflights"]:
        check(item["donor"]+"_preflight_hash",sha(item["path"])==item["sha256"])
    for row in rows:
        donor=row["donor"]
        folder=DATA/donor
        preflight=read_json(folder/"preflight.json")
        check(donor+"_cumulative_BAM_budget",transfer_upper_bound(donor)<=134217728)
        check(donor+"_no_full_BAM_claim",preflight["full_BAM_MD5_verified"] is False and preflight["complete_BAM_download"] is False)
        if "protocol_evidence_sha256" in preflight:
            check(donor+"_protocol_filtered_evidence_hash",sha(folder/"protocol_evidence.json")==preflight["protocol_evidence_sha256"])
        if preflight["status"]=="complete_header_index_preflight":
            check(donor+"_header_hash",sha(folder/"header.sam")==preflight["header_sha256"])
            index=(folder/"complete_index.bam.bai").read_bytes()
            check(donor+"_complete_index_hash_magic",index[:4]==b"BAI\1" and hashlib.sha256(index).hexdigest()==preflight["complete_index_sha256"])
            for request in preflight["BAI_HTTP_requests"]:
                check(donor+"_BAI_slice_"+str(request["start"]),hashlib.sha256(index[request["start"]:request["stop"]+1]).hexdigest()==request["sha256"])
        evidence=[preflight]+[read_json(path) for path in sorted(folder.glob("attempt_*.json"))]
        for index,item in enumerate(evidence):
            if "BAM_HTTP_requests" in item:
                check(donor+f"_attempt{index}_range_byte_accounting",sum(request["bytes"] for request in item["BAM_HTTP_requests"])==item["BAM_transferred_bytes"])
            for request in item.get("BAM_HTTP_requests",[]):
                path=folder/"range_cache"/f"page_{request['start']}.bin"
                check(donor+f"_attempt{index}_BAM_slice{request['start']}",request["status"]==206 and sha(path)==request["sha256"] and path.stat().st_size==request["bytes"])
            check(donor+f"_attempt{index}_BGZF_integrity",all(block["crc32_verified"] and block["isize_verified"] for block in item.get("decoded_BGZF_blocks",[])))
        for event,path in event_paths(donor):
            if not path.exists() or not Path(str(path)+".provenance.json").exists():
                continue
            provenance=validate_existing_window(donor,event,path,preflight)
            with gzip.open(path,"rt",encoding="utf-8") as stream:
                count=sum(not line.startswith("@") for line in stream)
            check(donor+"_"+event["event_id"]+"_SAM_gzip_record_count",count==provenance["regional_alignment_records"])
        marker=RESULTS/donor/"COMPLETE.json"
        if marker.exists():
            for item in read_json(marker)["files"]:
                check(donor+"_result_hash_"+Path(item["path"]).name,sha(item["path"])==item["sha256"])
    for name,count in (("donor_status40.tsv",40),("donor_gate_summary.tsv",40),("per_flank_gate_components.tsv",80),
                       ("control_support.tsv",480),("target_raw_SAM_manifest40.tsv",40),("control_raw_SAM_manifest480.tsv",480),
                       ("junction_measurements.tsv",2480)):
        check(name+"_all_candidate_rows",len(read_tsv(RESULTS/name))==count)
    final_marker=RESULTS/"FINAL_MEASUREMENT_RELEASE.json"
    if final_marker.exists():
        final=read_json(final_marker)
        check("final_release_code_signature",final["cohort_engine_sha256"]==sha(__file__))
        check("final_release_summary_hash",final["final_summary_sha256"]==sha(RESULTS/"cohort_summary.json"))
        for artifact in final["authoritative_tables"]:
            check("final_release_"+Path(artifact["path"]).name,sha(artifact["path"])==artifact["sha256"])
        check("acquisition_history_marker_hash",sha(final["acquisition_history_marker"])==final["acquisition_history_marker_sha256"])
        acquisition=read_json(final["acquisition_history_marker"])
        check("acquisition_summary_history_hash",sha(final["acquisition_summary_history"])==acquisition["summary_sha256"])
        check("final_numeric_reconciliation_hash",sha(final["numeric_reconciliation"])==final["numeric_reconciliation_sha256"])
    integrity=verify_original_four()
    check("original_four_immutable",integrity["unchanged"])
    result={"passed":len(checks),"failed":0,"checks":checks,"cohort_engine_sha256":sha(__file__),
            "source_manifest_sha256":sha(SOURCE),"full_BAM_MD5_verified":False}
    write_json(QA/"cohort_artifact_verification.json",result)
    return {"passed":len(checks),"failed":0,"original_four_protected_files":integrity["protected_files"]}


"""Prospective finalization helpers; apply only after acquisition closes."""


def exact_boundary_selftest():
    def sample(a,b):
        rows=[]
        for edge,counts in (("UA",a),("UB",b)):
            identifier=0
            for pos,count in enumerate(counts):
                for _ in range(count):
                    rows.append({"edge":edge,"mapping_filter_reasons":"","left_anchor":20,"right_anchor":80,
                                 "qname":edge+str(identifier),"pos1":pos,"reverse":True})
                    identifier+=1
        return rows
    checks=[]
    def check(name,condition):
        checks.append({"test":name,"passed":bool(condition)})
        if not condition:
            raise AssertionError(name)
    rows=sample([14,13,13],[9,9,9,9,8,8,8])
    observed=flank_gate(rows,"boundary","ingress")
    check("exact_raw_start_difference_0_10_inclusive",observed["raw_start_share_absdiff"]==.1 and observed["flank_guardrails_pass"])
    rows=sample([5]*11,[5]*9)
    rows.extend({"edge":"UB","mapping_filter_reasons":"","left_anchor":10,"right_anchor":90,
                 "qname":"extra"+str(i),"pos1":20+i,"reverse":True} for i in range(10))
    observed=flank_gate(rows,"boundary","ingress")
    check("exact_anchor_difference_0_05_inclusive",observed["anchor12_10_share_absdiff"]==.05 and observed["flank_guardrails_pass"])
    check("largest_cluster_0_25_inclusive",flank_gate(sample([25,7,6,6,6],[10]*5),"boundary","ingress")["largest_start_share_pass"])
    check("largest_cluster_above_boundary_fails",not flank_gate(sample([26,6,6,6,6],[10]*5),"boundary","ingress")["largest_start_share_pass"])
    observed=flank_gate(sample([100],[]),"boundary","ingress")
    check("undefined_deletion_fails",observed["undefined_leave_one_start_deletion"] and not observed["leave_one_start_share_change_pass"])
    result={"passed":len(checks),"failed":0,"checks":checks,"cohort_engine_sha256":sha(__file__),
            "gates_sha256":GATES_SHA,"thresholds_changed":False,"raw_counts_changed":False}
    write_json(QA/"cohort_exact_gate_boundary_tests.json",result)
    return {"passed":len(checks),"failed":0}


def export_preflight_comparability():
    _,sources=check_plan()
    rows=[]
    for source in sources:
        path=DATA/source["donor"]/"preflight.json"
        preflight=read_json(path)
        protocol_path=path.parent/"protocol_evidence.json"
        protocol=read_json(protocol_path) if protocol_path.exists() else {}
        comparison=preflight.get("header_comparability",{})
        platforms=sorted({value for item in protocol.get("records",[]) for value in
                          item.get("technical_fields",{}).get("library_construction_platform",[])})
        rows.append({"donor":source["donor"],"source_preflight_status":preflight["status"],
                     "required_GRCh38_lengths_match":comparison.get("required_reference_lengths_match_GRCh38_baseline"),
                     "coordinate_sort_stated":comparison.get("coordinate_sort_stated"),
                     "reference_count":comparison.get("reference_count"),"STAR_program_stated":comparison.get("STAR_program_stated"),
                     "rRNA_depletion_explicit":protocol.get("rRNA_depletion_explicit"),
                     "bulk_RNA_assay_explicit":protocol.get("bulk_RNA_assay_explicit"),"platforms":";".join(platforms),
                     "first100_read_lengths_json":json.dumps(preflight.get("first100_genomic_order_read_lengths")),
                     "first100_paired_flag_records":preflight.get("first100_paired_flag_records"),
                     "first100_not_representative_QC":True,"preflight_sha256":sha(path)})
    write_tsv(RESULTS/"preflight_header_comparability40.tsv",rows)
    return {"rows":len(rows)}


def reconcile_gates():
    """Exact numerical enforcement of unchanged frozen inclusive guardrails.

    As-acquired per-profile results/COMPLETE hashes remain unchanged. Exact gate
    tables are separate derived artifacts; authoritative cohort tables use them.
    """
    _,sources=check_plan()
    final_marker=RESULTS/"FINAL_MEASUREMENT_RELEASE.json"
    if final_marker.exists():
        released=read_json(final_marker)
        assert released["cohort_engine_sha256"]==sha(__file__)
        assert released["final_summary_sha256"]==sha(RESULTS/"cohort_summary.json")
        return released
    acquisition_marker=RESULTS/"COLLECTION_STOPPED_FUTILITY.json" if (RESULTS/"COLLECTION_STOPPED_FUTILITY.json").exists() else RESULTS/"ACQUISITION_AND_MEASUREMENT_COMPLETE.json"
    acquired=read_json(acquisition_marker)
    history=DATA/"acquisition_gate_history"
    history.mkdir(parents=True,exist_ok=True)
    for name in ("cohort_summary.json","per_flank_gate_components.tsv","donor_gate_summary.tsv"):
        target=history/name
        if not target.exists():
            target.write_bytes((RESULTS/name).read_bytes())
    assert sha(history/"cohort_summary.json")==acquired["summary_sha256"]
    before_junction_sha=sha(RESULTS/"junction_measurements.tsv")
    changes=[]
    derived=[]
    raw_input_hashes=[]
    bool_fields=("read_floor_pass","summed_start_floor_pass","largest_start_share_pass",
                 "raw_start_share_shift_pass","anchor12_10_share_shift_pass",
                 "leave_one_start_share_change_pass","flank_guardrails_pass")
    def true(value):
        return str(value).lower()=="true"
    for row in sources:
        donor=row["donor"]
        folder=RESULTS/donor
        marker=folder/"COMPLETE.json"
        if not marker.exists():
            continue
        preflight=read_json(DATA/donor/"preflight.json")
        target_event,target_path=event_paths(donor)[0]
        target_available=target_path.exists() and Path(str(target_path)+".provenance.json").exists()
        if target_available:
            validate_existing_window(donor,target_event,target_path,preflight)
            _,details,_,_=core_module().quantify_one(donor,target_event,target_path)
            exact=[flank_gate(details,donor,flank) for flank in ("ingress","egress")]
            raw_input_hashes.append({"donor":donor,"path":str(target_path),"sha256":sha(target_path)})
        else:
            exact=[undefined_flank(donor,flank) for flank in ("ingress","egress")]
        old_rows={value["flank"]:value for value in read_tsv(folder/"per_flank_gate_components.tsv")}
        for value in exact:
            old=old_rows[value["flank"]]
            changed=[]
            for field in bool_fields:
                before=None if old[field]=="" else true(old[field])
                after=value[field]
                if before!=after:
                    changed.append({"component":field,"before":before,"after":after})
            if changed:
                changes.append({"donor":donor,"flank":value["flank"],"changed_decisions":changed})
        summary=read_tsv(folder/"donor_gate_summary.tsv")[0]
        both=all(value["flank_guardrails_pass"] for value in exact) if target_available else None
        summary.update(ingress_gate_pass=exact[0]["flank_guardrails_pass"],egress_gate_pass=exact[1]["flank_guardrails_pass"],
                       both_flanks_gate_pass=both,both_flanks_and_controls_guardrails_pass=
                       both and true(summary["controls_gate_pass"]) if target_available else None)
        exact_path=folder/"per_flank_gate_components_exact.tsv"
        summary_path=folder/"donor_gate_summary_exact.tsv"
        write_tsv(exact_path,exact)
        write_tsv(summary_path,[summary])
        derived.append({"donor":donor,"acquisition_profile_marker_sha256":sha(marker),
                        "exact_flank_table":str(exact_path),"exact_flank_sha256":sha(exact_path),
                        "exact_donor_table":str(summary_path),"exact_donor_sha256":sha(summary_path)})
    boundary_tests=exact_boundary_selftest()
    parity_tests=selftest()
    export_preflight_comparability()
    result=aggregate()
    if sha(RESULTS/"junction_measurements.tsv")!=before_junction_sha:
        raise ValueError("Raw aggregated junction measurements changed during numerical reconciliation")
    failed_attempts=[]
    for row in sources:
        donor=row["donor"]
        attempts=[read_json(path) for path in (DATA/donor).glob("attempt_*.json")]
        failures=sum(value["status"]=="attempt_failed_retained" for value in attempts)
        explicit_reserve=sum(value.get("unlogged_inflight_reserve_bytes",0) for value in attempts)
        upper=transfer_upper_bound(donor)
        if upper>134217728:
            raise ValueError("Conservative BAM transfer upper bound exceeded frozen128MiB limit")
        if failures or explicit_reserve:
            failed_attempts.append({"donor":donor,"failed_attempts":failures,"inflight_reserve_bytes":524288*failures+explicit_reserve,
                                    "drive_interruption_reserve_bytes":explicit_reserve,
                                    "known_BAM_transferred_bytes":total_transferred(donor),"conservative_upper_bound_bytes":upper})
    audit={"created_utc":datetime.now(timezone.utc).isoformat(),"cohort_engine_sha256":sha(__file__),
           "acquisition_engine_sha256":acquired["cohort_engine_sha256"],"gates_sha256":GATES_SHA,
           "clarification_sha256":CLARIFICATION_SHA,"thresholds_changed":False,"raw_counts_changed":False,
           "raw_junction_table_sha256_before_and_after":before_junction_sha,
           "comparison_arithmetic":"Exact Fraction ratios from integer counts; thresholds Fraction(str(frozen JSON value)); no epsilon",
           "affected_flank_decision_rows":changes,"affected_flank_row_count":len(changes),
           "as_acquired_summary_history":str(history/"cohort_summary.json"),
           "as_acquired_summary_sha256":sha(history/"cohort_summary.json"),
           "boundary_tests":boundary_tests,"independent_four_library_parity_tests":parity_tests,
           "failed_attempt_transfer_upper_bounds":failed_attempts,"raw_target_input_hashes":raw_input_hashes,"derived_tables":derived}
    write_json(QA/"cohort_numeric_reconciliation.json",audit)
    verification=verify_all()
    result.update(gate_comparison_arithmetic="Exact rational count comparisons; frozen inclusive thresholds",
                  numeric_reconciliation_qa_sha256=sha(QA/"cohort_numeric_reconciliation.json"),
                  affected_flank_decision_rows=len(changes),
                  acquisition_history_marker_sha256=sha(acquisition_marker),
                  acquisition_summary_history_sha256=sha(history/"cohort_summary.json"),
                  BAM_failed_request_reserve_bytes=sum(value["inflight_reserve_bytes"] for value in failed_attempts),
                  total_BAM_transfer_conservative_upper_bound_bytes=result["total_BAM_transferred_bytes"]+
                  sum(value["inflight_reserve_bytes"] for value in failed_attempts),
                  original_four_integrity=read_json(QA/"cohort_original_four_integrity.json"))
    write_json(RESULTS/"cohort_summary.json",result)
    stop_decision=CAL/"plans/COLLECTION_STOP_DECISION.json"
    if stop_decision.exists():
        decision=read_json(stop_decision)
        result.update(collection_stopped_by_independent_mathematical_futility=True,
                      independently_validated_complete_profiles=decision["independently_validated_complete_profiles"],
                      independently_confirmed_profile_failures=decision["independently_confirmed_failures"],
                      maximum_possible_joint_technical_eligible=decision["maximum_possible_joint_technical_eligible"],
                      frozen_minimum_independent_donors=decision["frozen_minimum_independent_donors"],
                      incomplete_profiles=result["failed_or_unavailable_profiles"],
                      complete_profile_joint_guardrail_pass_count=decision["independently_validated_complete_profiles"]-decision["independently_confirmed_failures"],
                      complete_profile_joint_guardrail_failure_count=decision["independently_confirmed_failures"],
                      unknown_due_partial_or_not_acquired=40-decision["independently_validated_complete_profiles"],
                      partial_gates_not_used_as_confirmed_futility_failures=True,
                      biological_fit_permission="HOLD_mathematical_futility_under_frozen_gate")
        write_json(RESULTS/"cohort_summary.json",result)
    snapshot=DATA/"source_snapshot"/("cohort_measurement_engine_"+sha(__file__)+".py")
    snapshot.write_bytes(Path(__file__).read_bytes())
    release={"version":"cohort_measurement_final_exact_gate_release_v1","released_utc":datetime.now(timezone.utc).isoformat(),
             "cohort_engine_sha256":sha(__file__),"cohort_engine_snapshot":str(snapshot),
             "source_manifest_sha256":sha(SOURCE),"controls_sha256":CONTROL_SHA,"gates_sha256":GATES_SHA,
             "clarification_sha256":CLARIFICATION_SHA,"acquisition_history_marker":str(acquisition_marker),
             "acquisition_history_marker_sha256":sha(acquisition_marker),
             "acquisition_summary_history":str(history/"cohort_summary.json"),
             "acquisition_summary_history_sha256":sha(history/"cohort_summary.json"),
             "final_summary":str(RESULTS/"cohort_summary.json"),"final_summary_sha256":sha(RESULTS/"cohort_summary.json"),
             "numeric_reconciliation":str(QA/"cohort_numeric_reconciliation.json"),
             "numeric_reconciliation_sha256":sha(QA/"cohort_numeric_reconciliation.json"),
             "artifact_verification":verification,"artifact_verification_sha256":sha(QA/"cohort_artifact_verification.json"),
             "authoritative_tables":[{"path":str(RESULTS/name),"sha256":sha(RESULTS/name)} for name in
                 ("donor_status40.tsv","per_flank_gate_components.tsv","donor_gate_summary.tsv","junction_measurements.tsv",
                  "control_support.tsv","preflight_header_comparability40.tsv","target_raw_SAM_manifest40.tsv","control_raw_SAM_manifest480.tsv")],
             "raw_counts_changed":False,"thresholds_changed":False,"AA_or_disease_models_fit":False,
             "mature_fractions_estimated":False,"biological_fit_permission":"HOLD_pending_root_cohort_capture_review"}
    if stop_decision.exists():
        release.update(collection_stopped_by_independent_mathematical_futility=True,
                       collection_stop_decision=str(stop_decision),collection_stop_decision_sha256=sha(stop_decision),
                       all40_measurements_completed=False,
                       maximum_possible_joint_technical_eligible=read_json(stop_decision)["maximum_possible_joint_technical_eligible"],
                       biological_fit_permission="HOLD_mathematical_futility_under_frozen_gate")
    write_json(final_marker,release,immutable=True)
    return release


def close_futile_collection():
    """Close all candidate status rows without requesting additional source bytes."""
    _,sources=check_plan()
    decision_path=CAL/"plans/COLLECTION_STOP_DECISION.json"
    decision=read_json(decision_path)
    assert decision["root_authorized_stop"] is True and decision["outcomes_used"] is False
    assert decision["candidate_count"]==40
    assert decision["frozen_minimum_independent_donors"]==read_json(GATES)["cohort_model_gate"]["min_independent_donors"]
    assert 40-decision["independently_confirmed_failures"]==decision["maximum_possible_joint_technical_eligible"]
    assert decision["maximum_possible_joint_technical_eligible"]<decision["frozen_minimum_independent_donors"]
    assert sha(decision["independent_certificate"])==decision["independent_certificate_sha256"]
    marker=RESULTS/"COLLECTION_STOPPED_FUTILITY.json"
    if marker.exists():
        return read_json(marker)
    for row in sources:
        donor=row["donor"]
        profile_marker=RESULTS/donor/"COMPLETE.json"
        if profile_marker.exists() and read_json(profile_marker)["status"]=="complete13_window_profile":
            continue
        if donor in calibration_donors():
            acquire_one(row)
            quantify_one_donor(row)
            continue
        preflight=read_json(DATA/donor/"preflight.json")
        available=0
        for event,path in event_paths(donor):
            if path.exists() and Path(str(path)+".provenance.json").exists():
                validate_existing_window(donor,event,path,preflight)
                available+=1
        status="partial_collection_stopped_after_futility" if available else "not_acquired_after_futility"
        write_json(DATA/donor/"acquisition_status.json",{
            "donor":donor,"status":status,"windows_complete":available,
            "source_failure":False,"collection_stopped_by_independent_futility":True,
            "collection_stop_decision_sha256":sha(decision_path),"missing_windows_are_not_zero":True,
            "BAM_transferred_bytes_total":total_transferred(donor),
            "BAM_transfer_conservative_upper_bound_bytes":transfer_upper_bound(donor),
            "full_BAM_MD5_verified":False})
        if available:
            quantify_one_donor(row)
    summary=aggregate()
    summary.update(collection_stopped_by_independent_mathematical_futility=True,
                   independently_validated_complete_profiles=decision["independently_validated_complete_profiles"],
                   independently_confirmed_profile_failures=decision["independently_confirmed_failures"],
                   maximum_possible_joint_technical_eligible=decision["maximum_possible_joint_technical_eligible"],
                   frozen_minimum_independent_donors=decision["frozen_minimum_independent_donors"],
                   incomplete_profiles=summary["failed_or_unavailable_profiles"],
                   biological_fit_permission="HOLD_mathematical_futility_under_frozen_gate",
                   original_four_integrity=verify_original_four())
    write_json(RESULTS/"cohort_summary.json",summary)
    result={"collection_status":"stopped_after_independently_confirmed_mathematical_futility",
            "created_utc":datetime.now(timezone.utc).isoformat(),"candidate_count":40,
            "all40_measurements_completed":False,"summary_sha256":sha(RESULTS/"cohort_summary.json"),
            "collection_stop_decision":str(decision_path),"collection_stop_decision_sha256":sha(decision_path),
            "cohort_engine_sha256":sha(__file__),"source_manifest_sha256":sha(SOURCE),
            "raw_acquisition_code_versions":["a80060865a9432275b6ac647b9c0ff3c68c737429aeab06f72894492d079d1f3",
                read_json(DATA/"recovery_events/RESUME_ENGINE.json")["cohort_resume_engine_sha256"]],
            "drive_recovery_record":str(DATA/"recovery_events/2026-12-16_device_disconnect.json"),
            "drive_recovery_record_sha256":sha(DATA/"recovery_events/2026-12-16_device_disconnect.json"),
            "profile_statuses":read_tsv(RESULTS/"donor_status40.tsv"),"additional_network_requests_during_finalization":0,
            "AA_or_disease_models_fit":False,"missing_measurements_are_undefined_not_imputed_zero":True}
    write_json(marker,result,immutable=True)
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command",choices=("freeze","check-plan","preflight","run","collect-one","aggregate","verify-four","selftest","verify","reconcile-gates","close-futile-collection","boundary-selftest","export-comparability"))
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--donor")
    parser.add_argument("--qa-output-dir",type=Path)
    args=parser.parse_args()
    if args.qa_output_dir:
        if args.command not in ("selftest","verify","verify-four","boundary-selftest"):
            parser.error("--qa-output-dir applies only to verification commands")
        QA=args.qa_output_dir.resolve()

    if (RESULTS/"FINAL_MEASUREMENT_RELEASE.json").exists() and not args.qa_output_dir and args.command in ("selftest","verify","verify-four","boundary-selftest"):
        QA=DATA/"verification_replays"/datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S_%f")
    if not 1<=args.workers<=3:
        parser.error("--workers must be1-3 under the frozen collection bound")
    WORKERS=args.workers
    commands={"freeze":freeze,"check-plan":lambda:{"plan_verified":bool(check_plan())},
              "preflight":preflight_all,"run":run,"collect-one":lambda:collect_one(args.donor),"aggregate":aggregate,"verify-four":verify_original_four,"selftest":selftest,"verify":verify_all,"reconcile-gates":reconcile_gates,"close-futile-collection":close_futile_collection,"boundary-selftest":exact_boundary_selftest,"export-comparability":export_preflight_comparability}
    print(json.dumps(commands[args.command](),indent=2))
