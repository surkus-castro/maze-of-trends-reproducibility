"""Write the released per-scenario CSV files from a generated replicate table."""

from argparse import ArgumentParser
from pathlib import Path


def split_replicates(source: Path, destination: Path) -> None:
    destination.mkdir(parents=True, exist_ok=True)
    files = {}
    try:
        with source.open("rb") as records:
            header = next(records)
            for record in records:
                scenario = record.split(b",", 1)[0].decode("ascii").lower()
                if scenario not in {"separated", "close", "tie"}:
                    raise ValueError(f"Unexpected gain scenario: {scenario!r}")
                stream = files.get(scenario)
                if stream is None:
                    path = destination / f"{source.stem}-{scenario}.csv"
                    stream = path.open("wb")
                    files[scenario] = stream
                    stream.write(header)
                stream.write(record)
    finally:
        for stream in files.values():
            stream.close()


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    split_replicates(args.source, args.destination)
