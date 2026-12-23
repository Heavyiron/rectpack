"""Stage only the verified library and third-party notices for this wheel."""
import hashlib
import io
import json
import sys
import sysconfig
import tomllib
import urllib.request
import zipfile
from pathlib import Path


def main():
    root = Path(__file__).resolve().parents[1]
    release = json.loads((root / ".github/pypi-release.json").read_bytes())
    version = tomllib.loads((root / "pyproject.toml").read_text("utf-8"))["project"]["version"]
    if version != release["version"]:
        raise ValueError("Package and native release versions differ")
    platform = {"win-amd64": "windows", "linux-x86_64": "linux"}[sysconfig.get_platform()]
    filename = f"rectpack-{version}-{platform}-x86_64.zip"
    if len(sys.argv) > 1:
        data = (Path(sys.argv[1]) / filename).read_bytes()
    else:
        url = f"https://github.com/Heavyiron/rectpack/releases/download/v{version}/{filename}"
        with urllib.request.urlopen(url, timeout=60) as response:
            data = response.read()
    if hashlib.sha256(data).hexdigest() != release[platform]:
        raise ValueError(f"SHA-256 mismatch for {filename}")
    package = root / "python"
    notices = package / "notices"
    notices.mkdir(exist_ok=True)
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        if platform == "windows":
            for name in ["rectpack.dll", "notices/GCC-MinGW.txt", "notices/MinGW-w64.txt",
                         "notices/GPL-3.txt"]:
                (package / name).write_bytes(archive.read(name))
        else:
            (package / "librectpack.so").write_bytes(archive.read("librectpack.so"))
            # auditwheel bundles libgomp from the build host.
            (notices / "libgomp.txt").write_bytes(Path("/usr/share/doc/libgomp1/copyright").read_bytes())
            (notices / "GPL-3.txt").write_bytes(Path("/usr/share/common-licenses/GPL-3").read_bytes())
    print(f"Verified and staged {filename}")


if __name__ == "__main__":
    main()
