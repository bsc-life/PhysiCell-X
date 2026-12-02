#!/usr/bin/env python3
# coding: utf-8

import os
import argparse
import json
import platform
import urllib.request
import tarfile
import zipfile
import sys
import tempfile


REQUIRED_FILES = {
    "coin-or": (
        "include/coin/CoinPackedMatrix.hpp",
        "include/coin/ClpSimplex.hpp",
        "lib/libClp.a",
        "lib/libCoinUtils.a",
    ),
    "libsbml": (
        "include/sbml/SBMLTypes.h",
        "lib/libsbml-static.a",
    ),
}

def get_os_arch():
    """Determine the operating system and architecture."""
    os_type = platform.system().lower()
    arch = platform.machine().lower()

    if os_type == 'linux':
        return 'linux-x64' if arch in ('x86_64', 'amd64') else 'linux-x86'
    elif os_type == 'darwin':
        if arch == 'arm64':
            return 'osx-arm64'
        elif arch == 'x86_64':
            return 'osx-x86_64'
        print(f"Unsupported architecture: {os_type} : {arch}")
        sys.exit(1)
    elif os_type.startswith('win'):
        return 'win64' if arch == 'amd64' else 'win32'
    else:
        print(f"Unsupported OS: {os_type}")
        sys.exit(1)

def ensure_directory_exists(path):
    """Create directory if it does not exist."""
    if not os.path.exists(path):
        os.makedirs(path)

def download_and_extract(url, dest_path, is_zip=False):
    """Download and extract a package from a URL."""
    ensure_directory_exists(dest_path)
    filename = url.rsplit('/', 1)[-1]
    suffix = ".zip" if is_zip else ".tar.gz"
    file_path = None
    try:
        with tempfile.NamedTemporaryFile(
            prefix="physicell-fba-", suffix=suffix, delete=False
        ) as archive:
            file_path = archive.name
        print(f"Downloading {filename} from {url}...")
        urllib.request.urlretrieve(url, file_path)

        print(f"Extracting {filename}...")
        if is_zip:
            with zipfile.ZipFile(file_path, 'r') as zip_ref:
                zip_ref.extractall(dest_path)
        else:
            with tarfile.open(file_path, 'r:gz') as tar_ref:
                tar_ref.extractall(dest_path)
    finally:
        if file_path and os.path.exists(file_path):
            os.remove(file_path)
    print(f"{filename} installed successfully.\n")


def missing_package_files(package, package_path):
    """Return required files absent from an otherwise populated package."""
    return [
        relative_path
        for relative_path in REQUIRED_FILES[package]
        if not os.path.isfile(os.path.join(package_path, relative_path))
    ]

def main():
    # Define paths
    current_folder = os.path.abspath(os.path.dirname(__file__))
    base_folder = os.path.abspath(os.path.join(current_folder, os.pardir))
    default_libs_path = os.path.join(base_folder, "addons", "dFBA", "ext")

    # Load package information
    json_packages = os.path.join(base_folder, 'beta', 'fba_packages.json')
    with open(json_packages) as fh:
        packages_dict = json.load(fh)

    parser = argparse.ArgumentParser(
        description="Install the prebuilt dependencies required by the dFBA addon."
    )
    parser.add_argument(
        "--pkg", choices=tuple(REQUIRED_FILES),
        help="install or repair only this package (default: all packages)",
    )
    parser.add_argument(
        "--arch", default=get_os_arch(),
        help="package architecture key from beta/fba_packages.json",
    )
    args = parser.parse_args()

    # Install packages
    packages = (args.pkg,) if args.pkg else tuple(REQUIRED_FILES)
    for pkg in packages:
        pkg_path = os.path.join(default_libs_path, pkg)
        missing = missing_package_files(pkg, pkg_path)
        if not missing:
            print(f"Package {pkg} is complete. Skipping...")
            continue

        print(f"Package {pkg} is missing: {', '.join(missing)}")
        pkg_dict = packages_dict.get(pkg, {}).get(args.arch)
        if not pkg_dict:
            parser.error(f"no package information found for {pkg} on {args.arch}")

        url = pkg_dict['url']
        is_zip = url.endswith("zip")
        download_and_extract(url, pkg_path, is_zip)
        missing = missing_package_files(pkg, pkg_path)
        if missing:
            parser.error(
                f"{pkg} archive did not provide required files: {', '.join(missing)}"
            )

if __name__ == "__main__":
    main()
