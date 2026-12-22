"""Render publication multipanels from the verified r4 numerical outputs.

Figures can include donor points and must be generated outside the public code
repository. No raw/derived donor-level data or rendered research figures are
bundled with this script.
"""
from pathlib import Path
import argparse
import json


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-root',type=Path,required=True)
    parser.add_argument('--results-dir',type=Path,required=True)
    parser.add_argument('--output-dir',type=Path,required=True)
    parser.add_argument('--group',choices=['all','main','supplementary'],default='all')
    args=parser.parse_args()
    repository=Path(__file__).resolve().parents[1]
    source,results,output=[x.resolve() for x in [args.source_root,args.results_dir,args.output_dir]]
    for label,path in [('source',source),('results',results),('figure output',output)]:
        if path==repository or repository in path.parents or path in repository.parents:
            parser.error(label+' must be outside the public code repository and its ancestors')
    if output==source or source in output.parents or output in source.parents:
        parser.error('Figure output and original input directories must be disjoint')
    if not source.is_dir() or not results.is_dir():
        parser.error('Source and verified results directories must already exist')
    from publication_figures.style import Context
    context=Context(results,source,output)
    if args.group in ['all','main']:
        from publication_figures import main13,main2,main45
        for module in [main13,main2,main45]:
            module.build(context)
    if args.group in ['all','supplementary']:
        from publication_figures import supplementary
        supplementary.build(context)
    report=dict(scope='Data-driven figures from declared verified results; no new inferential models.',
                formats=['SVG vector','PDF vector','PNG 300 dpi'],
                font='Arial',width_inches=7.4,figure_count=len(context.records),figures=context.records)
    (output/'figure_manifest.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(f'Rendered {len(context.records)} figures outside the public repository.',flush=True)


if __name__=='__main__':
    main()
