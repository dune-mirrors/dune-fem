import importlib.metadata
import shutil
import subprocess
import tempfile
from pathlib import Path


TUTORIAL_REPO = "https://github.com/dune-project/dune-fem-tutorial.git"
MANIFEST = "tutorial-manifest.txt"

LEGACY_EXCLUDE = {
    "conf.py",
    "static",
    "templates",
    "profile_default",
}

LEGACY_EXCLUDE_SUFFIXES = {".rst"}


def _tutorial_version():
    try:
        return importlib.metadata.version("dune-fem")
    except importlib.metadata.PackageNotFoundError:
        # check that dune-fem is present
        import dune.fem
        return "unstable"

def _branch_exists(ref):
    result = subprocess.run(
        [
            "git",
            "ls-remote",
            "--exit-code",
            "--heads",
            TUTORIAL_REPO,
            f"refs/heads/{ref}",
        ],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    return result.returncode == 0


def _copy_manifest_files(doc, target, manifest):
    for line in manifest.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue

        relative = Path(line)

        if relative.is_absolute() or ".." in relative.parts:
            raise RuntimeError(
                f"Invalid entry in {MANIFEST}: {line}"
            )

        source = doc / relative
        destination = target / relative

        if not source.is_file():
            raise RuntimeError(
                f"{MANIFEST} refers to missing file: doc/{line}"
            )

        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, destination)


def _copy_legacy_files(doc, target):
    for source in doc.rglob("*"):
        relative = source.relative_to(doc)

        if any(part in LEGACY_EXCLUDE for part in relative.parts):
            continue

        if (
            source.is_file()
            and source.suffix in LEGACY_EXCLUDE_SUFFIXES
        ):
            continue

        if source.is_file():
            destination = target / relative
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, destination)


def _download_tutorial(folder="fem_tutorial"):
    version = _tutorial_version()
    version_ref = f"tutorial/v{version}"

    if _branch_exists(version_ref):
        ref = version_ref
        print(f"Downloading dune-fem tutorial version {version}.")
    else:
        ref = "tutorial/unstable"
        print("No matching tutorial release found - downloading the unstable version.")

    target = Path(folder)

    if target.exists():
        raise RuntimeError(
            f"The directory '{folder}' already exists. "
            "Please remove it before downloading the tutorial."
        )

    with tempfile.TemporaryDirectory(
        prefix="dune-fem-tutorial-"
    ) as tmp:
        checkout = Path(tmp) / "tutorial"

        subprocess.run(
            [
                "git",
                "clone",
                "--quiet",
                "--depth",
                "1",
                "--branch",
                ref,
                TUTORIAL_REPO,
                str(checkout),
            ],
            check=True,
        )

        doc = checkout / "doc"
        manifest = checkout / MANIFEST

        if not doc.is_dir():
            raise RuntimeError(
                "The tutorial repository does not contain a doc "
                f"directory at ref '{ref}'."
            )

        target.mkdir(parents=True)

        if manifest.is_file():
            _copy_manifest_files(doc, target, manifest)
        else:
            if ref == "tutorial/unstable":
                raise RuntimeError(
                    "The tutorial/unstable branch does not contain "
                    f"{MANIFEST}."
                )

            print(
                "Tutorial manifest not found; "
                "using legacy tutorial layout."
            )
            _copy_legacy_files(doc, target)

    print("###########################################################################")
    print(
        f"## The tutorial is now located in the '{folder}' folder."
    )

    try:
        import matplotlib  # noqa: F401
    except ImportError:
        print(
            "## Note: some of the examples require the "
            "installation of 'matplotlib'."
        )

    try:
        import scipy  # noqa: F401
    except ImportError:
        print(
            "## Note: some of the examples require the "
            "installation of 'scipy'."
        )

    print("###########################################################################")
