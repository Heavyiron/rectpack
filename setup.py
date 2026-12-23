"""Platform wheels use ctypes and do not link to a particular Python ABI."""
import sysconfig
from pathlib import Path

from setuptools import Distribution, setup
from setuptools.command.bdist_wheel import bdist_wheel


class NativeDistribution(Distribution):
    def has_ext_modules(self):
        return True


class NativeWheel(bdist_wheel):
    def get_tag(self):
        return "py3", "none", super().get_tag()[2]

    def run(self):
        platform = sysconfig.get_platform()
        libs = {"win-amd64": "rectpack.dll", "linux-x86_64": "librectpack.so"}
        if platform not in libs:
            raise RuntimeError(f"Unsupported wheel platform: {platform}")
        present = {name for name in libs.values() if (Path("python") / name).is_file()}
        if present != {libs[platform]}:
            raise RuntimeError("Run python tools/stage_native.py in a clean checkout first")
        super().run()


setup(distclass=NativeDistribution, cmdclass={"bdist_wheel": NativeWheel})
