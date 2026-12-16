"""Reproduce the counts, exact witnesses, and gain check. Python 3.10+."""
import argparse
import csv
from fractions import Fraction as F
import json
from pathlib import Path
import tempfile
import generate
import verify
import gain
import witnesses

BASE = Path(__file__).resolve().parent
RATES = tuple(map(F, ('0','1/4','1/2','5/8','7/10','3/4')))
CASES = [(sigma,mode,7) for sigma in RATES for mode in ('full','faces')]
CASES.append((F(79,100),'triangles',8))


def name(sigma, mode, depth):
    return f"s{str(sigma).replace('/','-')}_d{depth}_{mode}.json"


def summary(data):
    s = data['summary']
    assert s['status'] == 'certified'
    dims = {'triangles':2,'faces':3,'full':5}
    dim = dims[data['mode']]
    ncontrols = (dim+1)*(dim+2)//2
    assert len(data['roots']) == s['completed_roots'] == s['initial_roots']
    assert s['parameter_cells'] == len(data['leaves'])
    assert s['parameter_splits'] == len(data['terminal_failures'])
    assert s['frequency_cells'] == sum(len(l['frequency_cells']) for l in data['leaves'])
    assert s['parameter_nodes'] == s['parameter_cells']+s['parameter_splits']
    assert s['attempted_control_polynomials'] == ncontrols*s['frequency_nodes']
    assert s['scalar_bernstein_identities'] == ncontrols*s['frequency_cells']
    return dict(sigma=data['shift_sigma'],route=data['mode'],
                frequency_depth_limit=data['settings']['max_frequency_depth'],
                initial_domains=len(data['roots']),domain_dimension=dim,
                controls_per_cell=ncontrols,parameter_cells=s['parameter_cells'],
                parameter_splits=s['parameter_splits'],attempted_intervals=s['frequency_nodes'],
                accepted_intervals=s['frequency_cells'],
                processed_controls=s['attempted_control_polynomials'],
                certificate_expansions=s['scalar_bernstein_identities'],
                maximum_parameter_depth=s['maximum_parameter_depth_seen'],
                positive_coefficients=7*s['scalar_bernstein_identities'],
                splits_above_zero=sum(F(t['interval'][0])>0 for t in data['terminal_failures']))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions (omit -O).")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true',help='check each archived proof by exact arithmetic')
    parser.add_argument('--rerun',action='store_true',help='rerun searches in a temporary directory, including unsuccessful trials')
    parser.add_argument('--write',action='store_true',help='rebuild CSV summary from the existing certificates')
    args=parser.parse_args()
    print('Gain:',json.dumps(gain.check()))
    assert witnesses.results==json.loads((BASE/'witnesses.json').read_text())
    print('Witnesses and simplex dimension passed.')
    rows=[]
    for sigma,mode,depth in CASES:
        path=BASE/'certificates'/name(sigma,mode,depth)
        data=json.loads(path.read_text())
        assert (F(data['shift_sigma']),data['mode'],data['settings']['max_frequency_depth'])==(sigma,mode,depth)
        rows.append(summary(data))
        if args.verify:
            out=verify.audit(path)
            assert out['positive_bernstein_coefficients']==rows[-1]['positive_coefficients']
            print(path.name, out['status'],flush=True)
        if args.rerun:
            with tempfile.TemporaryDirectory() as temp:
                generate.OUT=Path(temp)
                generate.one_run(mode,sigma,depth)
                copy=json.loads((generate.OUT/path.name).read_text())
                for key in ('roots','leaves','vertices','endpoint_certificate','terminal_failures'):
                    assert copy[key]==data[key], (path,key)
                assert summary(copy)==rows[-1]
                print(path.name,'search reproduced',flush=True)
    file=BASE/'comparison.csv'
    if args.write:
        with file.open('w',newline='',encoding='utf-8') as stream:
            writer=csv.DictWriter(stream,fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)
    with file.open(newline='',encoding='utf-8') as stream:
        assert list(csv.DictReader(stream))==[{k:str(v) for k,v in row.items()} for row in rows]
    print('sigma, full, 15 faces, savings in processed controls')
    for full,faces in zip(rows[0:12:2],rows[1:12:2]):
        a,b=full['processed_controls'],faces['processed_controls']
        saving=F(100*(a-b),a)
        print(f"{full['sigma']:6} {a:8} {b:8} {float(saving):8.3f}%")
    print('All requested checks passed.')


if __name__=='__main__':
    main()
