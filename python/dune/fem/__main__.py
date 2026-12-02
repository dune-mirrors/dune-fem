from argparse import ArgumentParser
import subprocess, os
from pathlib import Path
from dune.fem import _download_tutorial

# note: the github actions will insert a
# __pypi_dochash__ on top of this file
try:
    _docHash = __pypi_dochash__
except NameError:
    # fallback for default
    _docHash = "master"

parser = ArgumentParser(description='Execute DUNE-FEM commands', prog='dune.fem')
subparsers = parser.add_subparsers(dest='command')

# Reader
parserConfigure = subparsers.add_parser('reader',
                  help='Environment variable export needed for paraview to find reader')
parserConfigure = subparsers.add_parser('readerpath',
                  help='Path to paraview file reader')
parserTutorial = subparsers.add_parser( "tutorial",
                  help="Copy the tutorial scripts and notebooks to a destination folder [fem_tutorial]")
parserTutorial.add_argument(
    "--destination",
    default="fem_tutorial",
    help="destination folder (default: ./fem_tutorial)",
)
args = parser.parse_args()

if args.command == 'reader':
    file_path = os.path.join(os.path.abspath(os.path.dirname(__file__)), "reader")
    print(f"Paste the following or run (in your .bashrc for example):",end="")
    print(f"export PV_PLUGIN_PATH=`python -m dune.fem readerpath`")
    print(f"export PV_PLUGIN_PATH={file_path}")
elif args.command == 'readerpath':
    file_path = os.path.join(os.path.abspath(os.path.dirname(__file__)), "reader")
    print(file_path)
elif args.command == 'tutorial':
    destination = Path(args.destination).expanduser().resolve()
    _download_tutorial._download_tutorial(destination)
