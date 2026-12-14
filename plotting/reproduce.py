"""Render publication panels from the frozen values shipped with iCow."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data" / "publication" / "numerical"
MAIN = {
    "Figure2": ("build_figure2.py", "Figure2_final"),
    "Figure3": ("build_revision.py", "Figure3_final"),
    "Figure4": ("place_original_map.py", "Figure4_version1_original_Escher"),
    "Figure5": ("draw_figure5.py", "previews/Figure5_B2_annotated"),
    "Figure6": ("build_figure6.py", "Figure6_final"),
}
EXTENDED = {
    "ED1": ("build_reconstruction_figures", "build_ed1"),
    "ED2": ("build_reconstruction_figures", "build_ed2"),
    "ED3": ("plot_atlas_evidence", "ed3"),
    "ED4": ("plot_atlas_evidence", "ed4"),
}


def export(stem, target, label):
    files = [path for path in stem.parent.glob(stem.name + ".*")
             if path.suffix in {".svg", ".pdf", ".png"}]
    if not any(path.suffix == ".svg" for path in files):
        raise RuntimeError(f"No vector drawing generated for {label}")
    for path in files:
        shutil.copyfile(path, target / (label + path.suffix))


def render_main(label, work, target, env):
    script, stem = MAIN[label]
    code = work if label == "Figure2" else work / "code"
    shutil.copytree(HERE / "main" / label, code, dirs_exist_ok=True)
    shutil.copyfile(HERE / "publication_style.py", code / "publication_style.py")
    (work / "qa").mkdir()
    (work / "previews").mkdir()
    (work / "source_data").symlink_to(DATA / label, target_is_directory=True)
    if label == "Figure2":
        (work / "data.json").symlink_to(DATA / label / "data.json")
    elif label == "Figure4":
        (work / "assets").symlink_to(DATA / label, target_is_directory=True)
    subprocess.run([sys.executable, str(code / script)], cwd=work, env=env, check=True)
    export(work / stem, target, label)


def render_supplement(label, work, target, env):
    code = work / "code"
    shutil.copytree(HERE / "supplement", code)
    shutil.copyfile(HERE / "publication_style.py", code / "publication_style.py")
    (work / "figures").mkdir()
    data = work / "data"
    data.mkdir()
    if label == "SF1-4":
        # The original calculation also writes the linkage and pathway order.
        shutil.copytree(DATA / "pathway_atlas", data / "pathway_atlas")
        subprocess.run([sys.executable, str(code / "build_pathway_atlas.py")],
                       cwd=code, env=env, check=True)
        for i in range(1, 5):
            name = f"SF{i}"
            export(work / "figures" / name, target, name)
        return
    if label in {"ED1", "ED2"}:
        (data / "Figure2").symlink_to(DATA / "Figure2", target_is_directory=True)
        shutil.copytree(DATA / "reconstruction", data / "reconstruction")
    else:
        (data / "atlas").symlink_to(DATA / "atlas", target_is_directory=True)
    module, function = EXTENDED[label]
    subprocess.run([sys.executable, "-c", f"from {module} import {function}; {function}()"],
                   cwd=code, env=env, check=True)
    export(work / "figures" / label, target, label)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    labels = [*MAIN, *EXTENDED, "SF1-4"]
    parser.add_argument("figure", choices=[*labels, "all"])
    parser.add_argument("--output", required=True, type=Path,
                        help="Directory for regenerated artwork")
    args = parser.parse_args()
    target = args.output.resolve()
    target.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="icow-figures-") as temporary:
        root = Path(temporary)
        env = {**os.environ, "MPLCONFIGDIR": str(root / "matplotlib"),
               "MPLBACKEND": "Agg", "PYTHONDONTWRITEBYTECODE": "1"}
        for label in labels if args.figure == "all" else [args.figure]:
            work = root / label
            work.mkdir()
            render = render_main if label in MAIN else render_supplement
            render(label, work, target, env)


if __name__ == "__main__":
    main()

