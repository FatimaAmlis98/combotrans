"""Regenerate the synthetic demonstration dataset (SYNTHETIC — NOT EXPERIMENTAL EVIDENCE)."""

from combotrans.demo import generate_demo
from combotrans.workflow import demo_dir

if __name__ == "__main__":
    print(generate_demo(demo_dir()))
