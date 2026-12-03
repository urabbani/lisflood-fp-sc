#!/usr/bin/env python3
"""
Build LISFLOOD-FP from integrated source.

Usage:
    python scripts/build_lisflood.py              # CPU-only build
    python scripts/build_lisflood.py --cuda        # GPU build (requires CUDA toolkit)
    python scripts/build_lisflood.py --force       # Rebuild even if binary exists
    python scripts/build_lisflood.py --clean       # Clean build directory first
"""

import argparse
import os
import platform
import shutil
import subprocess
import sys
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parent.parent
SOURCE_DIR = PROJECT_ROOT / "src" / "lisflood-fp"
BUILD_DIR = SOURCE_DIR / "build"


def find_binary() -> Path | None:
    """Find compiled LISFLOOD-FP binary."""
    candidates = [
        BUILD_DIR / "lisflood",
        BUILD_DIR / "lisflood.exe",
        BUILD_DIR / "Release" / "lisflood.exe",
    ]
    for path in candidates:
        if path.exists():
            return path
    return None


def _netcdf_headers_available() -> bool:
    """Check for NetCDF development headers (needed by the 'local' config)."""
    candidates = [
        Path("/usr/include/netcdf.h"),
        Path("/usr/local/include/netcdf.h"),
    ]
    return any(p.exists() for p in candidates)


def check_dependencies() -> list[str]:
    """Check for required build tools. Returns list of missing."""
    missing = []

    # Check cmake
    try:
        result = subprocess.run(["cmake", "--version"], capture_output=True, text=True)
        if result.returncode != 0:
            missing.append("cmake")
    except FileNotFoundError:
        missing.append("cmake")

    # Check nvcc (this fork only compiles with CUDA enabled)
    try:
        result = subprocess.run(["nvcc", "--version"], capture_output=True, text=True)
        if result.returncode != 0:
            missing.append("nvcc (CUDA toolkit)")
    except FileNotFoundError:
        missing.append("nvcc (CUDA toolkit)")

    # Check C++ compiler
    system = platform.system()
    if system == "Linux" or system == "Darwin":
        for compiler in ["g++", "c++"]:
            try:
                subprocess.run([compiler, "--version"], capture_output=True, text=True)
                break
            except FileNotFoundError:
                continue
        else:
            missing.append("g++ or compatible C++ compiler")
    elif system == "Windows":
        # MSVC is typically found by cmake
        pass

    return missing


CPU_BUILD_UNSUPPORTED = (
    "The integrated LISFLOOD-FP fork only compiles its solver dispatch with "
    "CUDA enabled (the CPU-only branch of main() is dead code upstream).\n"
    "Use --cuda: the resulting binary still runs CPU-only simulations when "
    "no GPU is present.\n"
    "If nvcc rejects the default gcc, pass --host-compiler g++-12 (or g++-11)."
)


def _reset_build_dir():
    """Clear CMake cache so configure can be retried with different options."""
    for name in ("CMakeCache.txt", "CMakeFiles"):
        target = BUILD_DIR / name
        if target.exists():
            shutil.rmtree(target) if target.is_dir() else target.unlink()


def _cuda_host_fallbacks() -> list[str]:
    """Older g++ versions usable as nvcc host compiler."""
    return [c for c in ["g++-12", "g++-11"] if shutil.which(c)]


def build(clean: bool = False, cuda: bool = False, jobs: int | None = None,
          host_compiler: str | None = None) -> Path:
    """
    Build LISFLOOD-FP from source.

    Args:
        clean: Remove build directory first
        cuda: Enable CUDA GPU acceleration (required by this fork)
        jobs: Number of parallel jobs (default: CPU count)
        host_compiler: Host C++ compiler for nvcc (auto-downgraded on
                       incompatibility)

    Returns:
        Path to compiled binary

    Raises:
        RuntimeError: If build fails
    """
    if not SOURCE_DIR.exists():
        raise FileNotFoundError(
            f"LISFLOOD-FP source not found at {SOURCE_DIR}\n"
            f"Source should be in src/lisflood-fp/"
        )

    if not cuda:
        raise RuntimeError(CPU_BUILD_UNSUPPORTED)

    # Check dependencies
    missing = check_dependencies()
    if missing:
        raise RuntimeError(
            f"Missing build dependencies: {', '.join(missing)}\n"
            f"Install them before building."
        )

    # Clean if requested
    if clean and BUILD_DIR.exists():
        print(f"Cleaning build directory: {BUILD_DIR}")
        shutil.rmtree(BUILD_DIR)

    # Create build directory
    BUILD_DIR.mkdir(parents=True, exist_ok=True)

    # Determine config file
    config_dir = SOURCE_DIR / "config"
    system = platform.system()

    if system == "Linux" or system == "Darwin":
        config_file = config_dir / "local"
    else:
        config_file = config_dir / "local"

    # The 'local' config requires NetCDF development headers. Fall back to
    # 'local-nonetcdf' when they are absent so CPU builds work out of the box.
    if not _netcdf_headers_available() and (config_dir / "local-nonetcdf").exists():
        print("NetCDF headers not found: building without NetCDF support")
        config_file = config_dir / "local-nonetcdf"

    if not config_file.exists():
        raise FileNotFoundError(
            f"CMake config not found: {config_file}\n"
            f"Expected a config file in {config_dir}"
        )

    # CMake configure
    print("\n--- Configuring LISFLOOD-FP ---")
    cmake_args = [
        "cmake", str(SOURCE_DIR),
        f"-D_CONFIG={config_file}",
    ]

    cmake_args.append("-D_CUDA=1")
    print("   CUDA GPU acceleration: ENABLED")
    if host_compiler:
        cmake_args.append(f"-DCMAKE_CUDA_HOST_COMPILER={host_compiler}")
        print(f"   CUDA host compiler: {host_compiler}")

    print(f"   Build directory: {BUILD_DIR}")
    print(f"   Platform: {system}")

    result = subprocess.run(
        cmake_args,
        cwd=BUILD_DIR,
        capture_output=True,
        text=True,
    )

    # nvcc + very recent gcc is a common incompatibility (_Float128 errors).
    # Retry once with an older g++ as host compiler before giving up.
    if result.returncode != 0 and not host_compiler:
        needs_older = any(
            s in (result.stderr + result.stdout)
            for s in ("_Float128", "unsupported GNU", "CMakeDetermineCUDACompiler")
        )
        fallbacks = _cuda_host_fallbacks()
        if needs_older and fallbacks:
            print(f"   nvcc/gcc incompatibility detected, retrying with {fallbacks[0]}")
            _reset_build_dir()
            return build(clean=False, cuda=cuda, jobs=jobs,
                        host_compiler=fallbacks[0])

    if result.returncode != 0:
        print(f"\nCMake configure failed:\n{result.stderr}")
        if any(s in (result.stderr + result.stdout) for s in ("_Float128", "unsupported GNU")):
            print("Hint: nvcc does not support this gcc version. "
                  "Install g++-12 and pass --host-compiler g++-12.")
        raise RuntimeError(f"CMake configure failed. See output above.")

    print("   CMake configure: OK")

    # Build
    print("\n--- Building LISFLOOD-FP ---")

    if jobs is None:
        try:
            jobs = os.cpu_count() or 4
        except Exception:
            jobs = 4

    make_result = subprocess.run(
        ["make", f"-j{jobs}"],
        cwd=BUILD_DIR,
        capture_output=True,
        text=True,
    )

    if make_result.returncode != 0:
        print(f"\nBuild failed:\n{make_result.stderr}")
        raise RuntimeError(f"Build failed. See output above.")

    # Find the binary
    binary = find_binary()
    if binary is None:
        raise RuntimeError(
            f"Build completed but binary not found in {BUILD_DIR}\n"
            f"Check the build output above."
        )

    # Make executable (Unix)
    if platform.system() != "Windows":
        binary.chmod(binary.stat().st_mode | 0o755)

    print(f"\n--- Build successful ---")
    print(f"   Binary: {binary}")
    print(f"   Size: {binary.stat().st_size / 1024 / 1024:.1f} MB")

    return binary


def main():
    parser = argparse.ArgumentParser(
        description="Build LISFLOOD-FP from vendored source",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--cuda", action="store_true",
        help="Enable CUDA GPU acceleration (required: this fork only builds with CUDA; "
             "the binary still runs CPU-only simulations without a GPU)",
    )
    parser.add_argument(
        "--host-compiler", type=str, default=None,
        help="Host C++ compiler for nvcc (e.g. g++-12) if the default gcc is rejected",
    )
    parser.add_argument(
        "--force", action="store_true",
        help="Rebuild even if binary already exists",
    )
    parser.add_argument(
        "--clean", action="store_true",
        help="Clean build directory before building",
    )
    parser.add_argument(
        "-j", "--jobs", type=int, default=None,
        help="Number of parallel build jobs (default: CPU count)",
    )

    args = parser.parse_args()

    # Check if binary already exists
    if not args.force and not args.clean:
        existing = find_binary()
        if existing:
            print(f"LISFLOOD-FP binary already exists: {existing}")
            print("Use --force to rebuild or --clean for a fresh build.")
            return 0

    try:
        binary = build(clean=args.clean, cuda=args.cuda, jobs=args.jobs,
                       host_compiler=args.host_compiler)
        print(f"\nReady to use. Set in config:")
        print(f'  executable: "{binary}"')
        print(f'  # or use:')
        print(f'  executable: "auto"')
        return 0
    except (FileNotFoundError, RuntimeError) as e:
        print(f"\nError: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
