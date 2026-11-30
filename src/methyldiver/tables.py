"""Transactional result directories and deterministic compressed TSV output."""
from contextlib import contextmanager
import csv
import gzip
import io
import os
from pathlib import Path
from tempfile import TemporaryDirectory


@contextmanager
def new_results(output):
    output = Path(output)
    if os.path.lexists(output):
        raise FileExistsError(f"Output already exists: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent, prefix=f".{output.name}.") as work:
        stage = Path(work) / "results"
        stage.mkdir()
        yield stage
        if os.path.lexists(output):
            raise FileExistsError(f"Output already exists: {output}")
        stage.rename(output)


@contextmanager
def tsv_output(path, columns):
    if path.suffix == ".gz":
        with path.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb",
                mtime=0, compresslevel=4) as packed, io.TextIOWrapper(packed, newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(columns)
            yield writer
    else:
        with path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(columns)
            yield writer
