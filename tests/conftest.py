import os
import sys
from pathlib import Path

# Tests import the files in the repo root. Set PIPELINE_DIR to test another folder.
ROOT = Path(os.environ.get("PIPELINE_DIR", Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(ROOT))
