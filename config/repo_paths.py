"""Read config/paths.yaml for the Python scripts (the R scripts read it in config/settings.R)."""
from pathlib import Path

import yaml

REPO_DIR = Path(__file__).resolve().parents[1]


def load_paths():
    """Return the entries of config/paths.yaml as absolute paths (relative ones are read from the repo root)."""
    f = REPO_DIR / "config" / "paths.yaml"
    if not f.exists():
        raise FileNotFoundError("config/paths.yaml not found - copy config/paths.example.yaml and edit it.")
    raw = yaml.safe_load(f.read_text())
    return {k: str(Path(v).expanduser() if Path(v).expanduser().is_absolute() else REPO_DIR / v) for k, v in raw.items()}
