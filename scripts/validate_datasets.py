"""Re-verify raw-file checksums and run QC on every processed dataset."""

from combotrans.config import data_dir
from combotrans.core.provenance import sha256_file
from combotrans.ingestion.generic_upload import load_processed
from combotrans.ingestion.manifest import list_manifests
from combotrans.quality.data_quality import run_quality

if __name__ == "__main__":
    for m in list_manifests():
        for f, digest in m.raw_files.items():
            p = data_dir() / "raw" / m.dataset_id / f
            print(m.dataset_id, f, "OK" if p.exists() and sha256_file(p) == digest else "FAIL")
        try:
            rep = run_quality(load_processed(m.dataset_id), max_blocks=200)
            print(f"  QC: {rep.overall_status.value} {rep.counts()}")
        except FileNotFoundError:
            print("  no processed table")
