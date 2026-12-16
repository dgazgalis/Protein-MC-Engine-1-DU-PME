"""Build script that compiles the C++17 dupme_gcmc binary during `pip install .`."""
from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

from setuptools import Distribution, setup
from setuptools.command.build_py import build_py as _build_py

ROOT = Path(__file__).resolve().parent

CPP_SOURCES = [
    "src/main.cpp",
    "src/config.cpp",
    "src/pme.cpp",
    "src/system.cpp",
    "src/recip.cpp",
    "src/engine.cpp",
    "src/selftest.cpp",
    "src/bench.cpp",
]


def _find_vcvars64() -> Path | None:
    vswhere = Path(os.environ.get("ProgramFiles(x86)", r"C:\Program Files (x86)")) / (
        r"Microsoft Visual Studio\Installer\vswhere.exe"
    )
    if vswhere.exists():
        try:
            out = subprocess.check_output(
                [
                    str(vswhere), "-latest", "-products", "*",
                    "-requires", "Microsoft.VisualStudio.Component.VC.Tools.x86.x64",
                    "-property", "installationPath",
                ],
                text=True,
            ).strip()
            if out:
                cand = Path(out) / r"VC\Auxiliary\Build\vcvars64.bat"
                if cand.exists():
                    return cand
        except Exception:
            pass
    for pf in (os.environ.get("ProgramFiles", r"C:\Program Files"), r"C:\Program Files (x86)"):
        for year in ("2022", "2019"):
            for ed in ("Community", "Professional", "Enterprise", "BuildTools"):
                cand = Path(pf) / "Microsoft Visual Studio" / year / ed / r"VC\Auxiliary\Build\vcvars64.bat"
                if cand.exists():
                    return cand
    return None


def _compile_msvc_direct(build_dir: Path) -> Path:
    vcvars = _find_vcvars64()
    if vcvars is None:
        raise RuntimeError("Could not find Visual Studio vcvars64.bat")
    bin_dir = build_dir / "bin"
    obj_dir = build_dir / "obj"
    bin_dir.mkdir(parents=True, exist_ok=True)
    obj_dir.mkdir(parents=True, exist_ok=True)
    exe = bin_dir / "dupme_gcmc.exe"
    srcs = " ".join(f'"{ROOT / s}"' for s in CPP_SOURCES)
    bat = build_dir / "_compile_msvc.bat"
    bat.write_text(
        f'@echo off\r\n'
        f'call "{vcvars}" >nul || exit /b 1\r\n'
        f'cl /nologo /std:c++17 /O2 /DNDEBUG /W4 /fp:precise /permissive- /EHsc /bigobj '
        f'/D_CRT_SECURE_NO_WARNINGS /D_USE_MATH_DEFINES '
        f'/DPOCKETFFT_NO_MULTITHREADING /DPOCKETFFT_CACHE_SIZE=16 '
        f'/I"{ROOT / "src"}" /external:I"{ROOT / "third_party" / "pocketfft"}" /external:W0 '
        f'/Fo"{obj_dir}\\\\" /Fe"{exe}" {srcs}\r\n',
        encoding="ascii",
    )
    subprocess.check_call(["cmd", "/c", str(bat)])
    return exe


def _compile_cpp_binary(build_dir: Path) -> Path:
    exe_name = "dupme_gcmc.exe" if os.name == "nt" else "dupme_gcmc"
    cmake = shutil.which("cmake")
    if cmake:
        try:
            if build_dir.exists():
                shutil.rmtree(build_dir, ignore_errors=True)
            build_dir.mkdir(parents=True, exist_ok=True)
            cfg_cmd = [cmake, "-S", str(ROOT), "-B", str(build_dir), "-DBUILD_TESTING=OFF"]
            if os.name != "nt":
                cfg_cmd.append("-DCMAKE_BUILD_TYPE=Release")
            subprocess.check_call(cfg_cmd)
            subprocess.check_call([cmake, "--build", str(build_dir), "--config", "Release"])
            exe = build_dir / "bin" / exe_name
            if not exe.exists():
                for cand in build_dir.rglob(exe_name):
                    exe = cand
                    break
            if exe.exists():
                return exe
        except Exception:
            if os.name != "nt":
                raise
    if os.name == "nt":
        return _compile_msvc_direct(build_dir)
    raise RuntimeError("CMake >= 3.16 and a C++17 compiler are required to compile dupme_gcmc.")


class BuildWithCpp(_build_py):
    def run(self):
        super().run()
        exe_name = "dupme_gcmc.exe" if os.name == "nt" else "dupme_gcmc"
        build_dir = ROOT / "build_pip"
        exe = _compile_cpp_binary(build_dir)

        dst_dir = Path(self.build_lib) / "dupme_gcmc" / "bin"
        dst_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy2(exe, dst_dir / exe_name)
        if os.name != "nt":
            os.chmod(dst_dir / exe_name, 0o755)

        if getattr(self, "editable_mode", False):
            ed_dir = ROOT / "dupme_gcmc" / "bin"
            ed_dir.mkdir(parents=True, exist_ok=True)
            shutil.copy2(exe, ed_dir / exe_name)
            if os.name != "nt":
                os.chmod(ed_dir / exe_name, 0o755)


class BinaryDistribution(Distribution):
    """Force platform-specific wheel tag since dupme_gcmc bundles a native C++17 binary."""
    def has_ext_modules(self):
        return True


setup(
    cmdclass={"build_py": BuildWithCpp},
    distclass=BinaryDistribution,
)
