import argparse
import json
from pathlib import Path
from .benchmark import benchmark


def main():
    parser=argparse.ArgumentParser(description='Benchmark existing RNA secondary-structure predictions')
    parser.add_argument('input',type=Path,help='TSV: id, family, reference, prediction')
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    print(json.dumps(benchmark(args.input,args.out),indent=2))

if __name__ == '__main__':
    main()
