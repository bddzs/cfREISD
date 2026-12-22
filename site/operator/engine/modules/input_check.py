from pathlib import Path


def check_inputs(input_dir):
    required = ["samples.tsv", "enzyme_input.tsv", "library_protocol.yaml", "targets.tsv"]
    for name in required:
        path = Path(input_dir) / name
        if not path.exists():
            raise FileNotFoundError(str(path))
        print("[OK]", path)

