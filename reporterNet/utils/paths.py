from pathlib import Path

# 1. Find the path to THIS file (reporterNet/utils/paths.py)
PACKAGE_DIR = Path(__file__).resolve().parent.parent

# 2. The root is one level up (the project folder)
PROJECT_ROOT = PACKAGE_DIR.parent

# 3. Define your static paths
DATA_DIR = PROJECT_ROOT / "data"
OUTPUT_DIR = PROJECT_ROOT / "outputs"
REF_DIR = PROJECT_ROOT / "references"

if __name__ == "__main__":
    print(f"Project root directory: {PROJECT_ROOT}")
    print(f"Data directory: {DATA_DIR}")
    print(f"Output directory: {OUTPUT_DIR}")
    print(f"Reference directory: {REF_DIR}")