"""Logging setup (standard library logging, one format across CLI, API and dashboard)."""

from __future__ import annotations

import logging
import os

_FORMAT = "%(asctime)s %(levelname)s %(name)s: %(message)s"


def get_logger(name: str) -> logging.Logger:
    root = logging.getLogger("combotrans")
    if not root.handlers:
        handler = logging.StreamHandler()
        handler.setFormatter(logging.Formatter(_FORMAT))
        root.addHandler(handler)
        root.setLevel(os.environ.get("COMBOTRANS_LOG_LEVEL", "INFO"))
    return logging.getLogger(name if name.startswith("combotrans") else f"combotrans.{name}")
