"""Download every dataset marked `access: automatic` and report manual ones.

    python scripts/download_datasets.py [--only nci_almanac]
"""

import argparse

from combotrans.config import load_config
from combotrans.core.exceptions import DataSourceUnavailableError
from combotrans.ingestion.download import download_dataset

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--only")
    a = ap.parse_args()
    for key, info in load_config("datasets")["datasets"].items():
        if a.only and key != a.only:
            continue
        if info["access"] == "api":
            continue
        try:
            print(f"{key}: downloaded {download_dataset(key)}")
        except DataSourceUnavailableError as exc:
            print(f"{key}: NOT downloaded — {exc}")
