"""Copy fixed local public-source snapshots; never modify source/project/r4 files."""
from datetime import datetime, timezone
import json
import shutil
from common import BASE, PROJECT, sha256, write_json

SOURCES = {
    'hpap_perifusion_long.tsv.gz': PROJECT/'code/data/processed/perifusion_long.tsv.gz',
    'hpap_perifusion_runs.tsv': PROJECT/'code/data/processed/perifusion_runs.tsv',
    'hpap_donors.tsv': PROJECT/'data_derived/donors.tsv',
    'hpap_r4_vanderbilt_clinical.tsv': PROJECT/'Submission_revision_r4_2026-11-24/release/retained_analyses/tables/cohort_Vanderbilt_clinical_manifest.tsv',
    'HIPP_published_source_data.zip': PROJECT/'data_external/incoming/MOESM4.zip',
    'HumanIslets_donor.csv': PROJECT/'Public_data_search_2026-11-23/portals/table_donor.csv',
    'HumanIslets_ephys_donor.csv': PROJECT/'Public_data_search_2026-11-23/portals/table_ephys_donor.csv',
    'HumanIslets_public_ephys_cell.csv': BASE/'coupling_preflight/public_humanislets_ephys_cell.csv',
    'coupling_preflight_primary_donors.tsv': BASE/'coupling_preflight/canonical_5mM_donor_features.tsv',
    'coupling_preflight_paired_cells.tsv': BASE/'coupling_preflight/canonical_5mM_complete_paired_cells.tsv',
}


def main():
    manifest = []
    for name, source in SOURCES.items():
        target = BASE/'data'/name
        digest = sha256(source)
        if target.exists():
            if sha256(target) != digest:
                raise RuntimeError(f'Existing frozen cache differs: {target}')
        else:
            shutil.copy2(source, target)
        if sha256(source) != digest or sha256(target) != digest:
            raise RuntimeError(f'Source/copy integrity failure: {source}')
        manifest.append({'path': target.relative_to(BASE).as_posix(),
                         'original_source': str(source), 'bytes': target.stat().st_size,
                         'sha256': digest})
    record = BASE/'data/source_manifest.json'
    if not record.exists():
        write_json(record, {'created_utc': datetime.now(timezone.utc).isoformat(),
                            'scope': 'Fixed public-source/eligibility caches. No live downloads at replay.',
                            'files': manifest})
    elif json.loads(record.read_text(encoding='utf-8'))['files'] != manifest:
        raise RuntimeError('Existing acquisition manifest differs.')
    print(f'Cached and SHA256-verified {len(manifest)} source files without changing originals.')


if __name__ == '__main__':
    main()
