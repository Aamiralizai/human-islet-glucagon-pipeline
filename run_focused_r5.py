"""Verify or assemble the focused r5 publication files from reviewed inputs."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
from pathlib import Path
import shutil
import xml.etree.ElementTree as ET
from zipfile import ZipFile

REPO = Path(__file__).resolve().parent
MANIFEST = REPO / "manifests/focused_submission.json"
SVG = "{http://www.w3.org/2000/svg}"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def digest(payload):
    return hashlib.sha256(payload).hexdigest()


def checked_file(parent, name):
    file = (parent / name).resolve()
    if not file.is_relative_to(parent.resolve()):
        raise ValueError(f"Path escapes its declared directory: {name}")
    return file


def verify_archive(path, tables):
    with ZipFile(path) as archive:
        inventory = json.loads(archive.read("manifest.json"))
        expected = {row["path"]: row for row in inventory["files"]}
        names = archive.namelist()
        if len(names) != len(set(names)) or set(names) != set(expected) | {"manifest.json"}:
            raise ValueError("Supplementary archive members differ from its manifest.")
        for name, row in expected.items():
            data = archive.read(name)
            if len(data) != row["bytes"] or digest(data) != row["sha256"]:
                raise ValueError(f"Supplementary archive checksum mismatch: {name}")
        for name in tables:
            reference = REPO / "reference_results/r5" / name
            if archive.read(f"r5_extensions/{name}") != reference.read_bytes():
                raise ValueError(f"Aggregate reference differs from the submitted table: {name}")
        return len(expected)



def manuscript_digest(path):
    hasher = hashlib.sha256()
    with ZipFile(path) as document:
        for name in sorted(document.namelist()):
            content = document.read(name)
            if name in ("word/document.xml", "word/_rels/document.xml.rels"):
                content = re.sub(
                    rb"(github.com/Aamiralizai/human-islet-glucagon-pipeline/commit/|commit )[a-f0-9]{40}",
                    rb"\g<1>COMMIT",
                    content,
                )
            hasher.update(name.encode("utf-8") + b"\0" + hashlib.sha256(content).digest())
    return hasher.hexdigest()

def verify(manifest, submission=None, project=None):
    for name, count in manifest["aggregate_reference_tables"].items():
        table = REPO / "reference_results/r5" / name
        with table.open(encoding="utf-8-sig", newline="") as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        if len(rows) != count:
            raise ValueError(f"Expected {count} model rows: {name}")
    code = read_json(REPO / "manifests/r5_extension_code.json")["files"]
    for row in code:
        if digest(checked_file(REPO, row["path"]).read_bytes()) != row["sha256"]:
            raise ValueError(f"Archived scientific code checksum mismatch: {row['path']}")
    print(f"Verified {len(code)} extension source files and {len(manifest['aggregate_reference_tables'])} aggregate tables.")
    if submission:
        for row in manifest["files"]:
            file = checked_file(submission, row["name"])
            if row.get("digest_type") == "manuscript":
                if manuscript_digest(file) != row["sha256"]:
                    raise ValueError(f"Manuscript content differs from the submission snapshot: {file.name}")
                continue
            data = file.read_bytes()
            if len(data) != row["bytes"] or digest(data) != row["sha256"]:
                raise ValueError(f"Focused submission file differs from the frozen snapshot: {file.name}")
            if file.suffix == ".svg" and ET.fromstring(data).tag != SVG + "svg":
                raise ValueError(f"Expected SVG: {file.name}")
        count = verify_archive(submission / "Supplementary_data_r5.zip", manifest["aggregate_reference_tables"])
        print(f"Verified {len(manifest['files'])} submission files and {count} numerical archive members.")
    if project:
        phases = read_json(REPO / "manifests/r5_source_map.json")["sources"]
        for phase in phases:
            for row in phase["files"]:
                file = checked_file(project, row["path"])
                if digest(file.read_bytes()) != row["sha256"]:
                    raise ValueError(f"Project source snapshot differs: {row['path']}")
        print(f"Verified provenance records for {len(phases)} local scientific phases.")


def anonymous_s8(source):
    """Keep the plotted data and replace the four original library labels."""
    payload = source.read_bytes()
    text_element = re.compile(rb"(<text\b[^>]*>)([^<]*)(</text>)")
    labels = [match[2] for match in text_element.finditer(payload)]
    legend = [label.removeprefix(b"HPAP-") for label in labels if re.fullmatch(rb"HPAP-\d{3}", label)]
    anonymous = tuple(f"L{i}".encode() for i in range(1, 5))
    if not legend and all(labels.count(label) == 4 for label in anonymous) and labels.count(b"Library") == 3:
        return payload
    if len(legend) != 4 or len(set(legend)) != 4 or any(labels.count(code) != 3 for code in legend):
        raise ValueError(f"Unexpected library labels in {source.name}")
    aliases = dict(zip(legend, anonymous))
    annotation = re.compile(rb"(\d{3})(?: / (\d{3}))?( in| out)")

    def relabel(match):
        label = match[2]
        if label == b"HPAP donor":
            label = b"Library"
        elif label.removeprefix(b"HPAP-") in aliases:
            label = aliases[label.removeprefix(b"HPAP-")]
        elif point := annotation.fullmatch(label):
            if all(code in aliases for code in point.groups()[:2] if code is not None):
                codes = (code for code in point.groups()[:2] if code is not None)
                label = b" / ".join(aliases[code] for code in codes) + point[3]
        return match[1] + label + match[3]

    result, _ = text_element.subn(relabel, payload)
    revised = [match[2] for match in text_element.finditer(result)]
    if revised.count(b"Library") != 3 or any(revised.count(label) != 4 for label in anonymous):
        raise ValueError(f"Library labels did not match across panels of {source.name}")
    for code in aliases:
        if any(re.search(rb"(?<![.\d])" + code + rb"(?![.\d])", label) for label in revised):
            raise ValueError(f"An original library label remains in {source.name}")
    return result


def anonymous_s10(source):
    """Relabel the same donors across the two S10 panels."""
    payload = source.read_bytes()
    axes = re.compile(rb'<g id="axes_([0-9]+)">')
    text = re.compile(rb"(<text\b[^>]*>)([^<]*)(</text>)")
    panels = list(axes.finditer(payload))
    sections = {}
    for i, match in enumerate(panels):
        if match[1] in (b"4", b"7"):
            start, end = match.start(), panels[i+1].start()
            sections[match[1]] = (start, end, payload[start:end])
    if set(sections) != {b"4", b"7"}:
        raise ValueError(f"Expected two donor panels in {source.name}")
    labels = [
        [m[2] for m in text.finditer(sections[panel][2]) if re.fullmatch(rb"\d{3}",m[2])]
        for panel in (b"4",b"7")
    ]
    if not any(labels) and all(len(re.findall(rb">M[0-9]{2}</text>",section)) == 21
                               for _,_,section in sections.values()):
        return payload
    if len(labels[0]) != 21 or len(set(labels[0])) != 21 or set(labels[0]) != set(labels[1]) or len(labels[1]) != 21:
        raise ValueError(f"Expected the same 21 donor ticks in both panels of {source.name}")
    aliases = {label: f"M{i:02d}".encode() for i,label in enumerate(labels[0],1)}
    aliases.update({b"Donor (HPAP ID)": b"Donor", b"Omitted donor (HPAP ID)": b"Omitted donor"})
    for start, end, section in reversed(list(sections.values())):
        section = text.sub(lambda m: m[1] + aliases.get(m[2],m[2]) + m[3], section)
        payload = payload[:start] + section + payload[end:]
    return payload


def assemble(manifest, core, extension, output):
    output = output.resolve()
    for directory in (REPO, core.resolve(), extension.resolve()):
        if output.is_relative_to(directory) or directory.is_relative_to(output):
            raise ValueError("Choose a new output directory disjoint from the repository and figure inputs.")
    files = {name: checked_file(core, original) for name, original in manifest["core_figures"].items()}
    files.update({name: checked_file(extension, name) for name in manifest["extension_figures"]})
    for file in files.values():
        tree = ET.parse(file)
        if tree.getroot().tag != SVG + "svg":
            raise ValueError(f"Expected SVG: {file.name}")
    output.mkdir(parents=True, exist_ok=False)
    for name, file in files.items():
        if name == "SupplementFigure8.svg":
            (output / name).write_bytes(anonymous_s8(file))
        elif name == "SupplementFigure10.svg":
            (output / name).write_bytes(anonymous_s10(file))
        else:
            shutil.copyfile(file, output / name)
    from scripts.build_workflow_figure import draw
    draw(output / "Figure1.svg")
    print(f"Assembled {len(files) + 1} SVGs in the final r5 figure order.")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    check = commands.add_parser("verify", help="Check the repository's r5 additions and optional local submission")
    check.add_argument("--submission-dir", type=Path, help="Original focused r5 submission snapshot")
    check.add_argument("--project-root", type=Path, help="Local scientific project containing r5 evidence")
    figure = commands.add_parser("assemble-figures", help="Apply final r5 numbering to rendered figure inputs")
    figure.add_argument("--core-figures", type=Path, required=True)
    figure.add_argument("--extension-figures", type=Path, required=True)
    figure.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    manifest = read_json(MANIFEST)
    try:
        if args.command == "verify":
            verify(manifest, args.submission_dir, args.project_root)
        else:
            assemble(manifest, args.core_figures, args.extension_figures, args.output_dir)
    except (OSError, KeyError, ValueError, ET.ParseError) as exc:
        parser.exit(1, f"{exc}\n")


if __name__ == "__main__":
    main()

