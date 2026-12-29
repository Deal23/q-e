#!/usr/bin/env python3
"""Exercise the Linux shared-density transport with synthetic data and no GPU."""
import ctypes as c
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def test(lib, case):
    api = c.CDLL(str(lib))
    api.qe_ph_pulay_map.argtypes = [c.c_int, c.c_int, c.c_int, c.POINTER(c.c_int), c.c_void_p]
    api.qe_ph_pulay_map.restype = c.c_void_p
    api.qe_ph_pulay_publish.argtypes = []
    api.qe_ph_pulay_publish.restype = c.c_int
    grid = (c.c_int * 3)(2, 3, 4)
    patterns = bytes(range(144))
    data = bytes(range(256)) * 4 + bytes(range(128))
    directory = Path(os.environ["QE_PRD_PRIVATE_DIR"])

    def attach(writer, rows=24, shape=grid, modes=patterns):
        return api.qe_ph_pulay_map(writer, rows, 3, shape, modes)

    if case == "writer":
        assert api.qe_ph_pulay_publish() != 0
        p = attach(1)
        assert p and not (directory / "pulay.ready").exists()
        c.memmove(p, data, len(data))
        run(lib, "second_writer")
        assert api.qe_ph_pulay_publish() == 0
        assert api.qe_ph_pulay_publish() != 0
        assert not (directory / "pulay.building").exists()
    elif case == "second_writer":
        assert not attach(1)
    elif case == "reader":
        p = attach(0)
        assert p and c.string_at(p, len(data)) == data
        assert api.qe_ph_pulay_publish() != 0
    elif case == "bad_metadata":
        assert not attach(0, rows=25)
        assert not attach(0, shape=(c.c_int * 3)(3, 2, 4))
        assert not attach(0, modes=patterns[::-1])
    elif case == "truncated":
        assert not attach(0)
    elif case == "public_dir":
        assert not attach(1)
    else:
        raise ValueError(case)


def run(lib, case):
    subprocess.run([sys.executable, "-B", __file__, str(lib), case], check=True, timeout=15)


def main():
    source = Path(__file__).resolve().parent / "PH/pulay_map.c"
    with tempfile.TemporaryDirectory() as build, tempfile.TemporaryDirectory(dir="/dev/shm") as d:
        lib = Path(build) / "map.so"
        subprocess.run([os.environ.get("CC", "cc"), "-std=c11", "-Wall", "-Wextra",
                        "-Werror", "-shared", "-fPIC", str(source), "-o", str(lib)], check=True)
        os.environ["QE_PRD_PRIVATE_DIR"] = d
        folder = Path(d)
        folder.chmod(0o750)
        run(lib, "public_dir")
        folder.chmod(0o700)
        reader = subprocess.Popen([sys.executable, "-B", __file__, str(lib), "reader"])
        try:
            run(lib, "writer")
            assert reader.wait(timeout=15) == 0
        finally:
            if reader.poll() is None:
                reader.kill()
                reader.wait()
        for case in ("reader", "bad_metadata", "second_writer"):
            run(lib, case)
        (folder / "pulay.ready").write_bytes(b"truncated")
        run(lib, "truncated")
    print("Shared Pulay mapping checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without Python optimization")
    if len(sys.argv) == 1:
        main()
    else:
        test(*sys.argv[1:])
