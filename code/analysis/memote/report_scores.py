#!/usr/bin/env python3
"""Read section and total MEMOTE scores from a study summary or a MEMOTE HTML report."""
import argparse
import json
from pathlib import Path

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('report',type=Path,nargs='+')
    print('report\tmetric\tscore_percent')
    for path in parser.parse_args().report:
        with path.open() as stream:
            if path.suffix.lower()=='.json':
                payload=json.load(stream)
            else:
                for line in stream:
                    if 'window.data = ' in line:
                        payload=json.JSONDecoder().raw_decode(line.partition('window.data = ')[2].lstrip())[0]
                        break
                else:
                    raise ValueError(f'No MEMOTE report payload in {path}')
        score=payload['score']
        for name,value in [('total_score',score['total_score'])]+[(s['section'],s['score']) for s in score['sections']]:
            print(f'{path.name}\t{name}\t{100*value:.4f}')
if __name__=='__main__':
    main()
