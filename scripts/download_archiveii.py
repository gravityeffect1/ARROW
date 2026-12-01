"""Acquire ArchiveII and verify against the reported run's CSV hash."""
import argparse
import hashlib
from pathlib import Path
from datasets import load_dataset

EXPECTED = "59a6279234fe55cb826db7d922518a9e07612d8539858571d5fba833bf0aa741"

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--revision", default=None, help="Optional upstream dataset commit")
    parser.add_argument("--allow-different", action="store_true", help="Explicitly accept a changed CSV snapshot")
    args = parser.parse_args()
    ds = load_dataset("multimolecule/archiveii", revision=args.revision)
    if len(ds) != 1:
        raise ValueError(f"Expected a single split; found {list(ds)}")
    split, data = next(iter(ds.items()))
    df = data.to_pandas()
    required = {"id", "sequence", "secondary_structure", "family"}
    if not required <= set(df):
        raise ValueError(f"Missing columns: {required-set(df)}")
    path = Path("data/archiveii.csv")
    path.parent.mkdir(parents=True, exist_ok=True)
    # Windows pandas exports CRLF; use that explicitly for portable hashing.
    payload = df.to_csv(index=False, lineterminator="\r\n").encode("utf-8")
    digest = hashlib.sha256(payload).hexdigest()
    if digest != EXPECTED and not args.allow_different:
        raise SystemExit(f"Dataset snapshot differs: {digest}. Expected {EXPECTED}. Review upstream revision before accepting with --allow-different.")
    if path.exists() and path.read_bytes() != payload:
        raise SystemExit(f"Refusing to overwrite {path}; move the existing file first.")
    path.write_bytes(payload)
    print(f"{split}: {len(df)} records; SHA-256 {digest}")

if __name__ == "__main__":
    main()
