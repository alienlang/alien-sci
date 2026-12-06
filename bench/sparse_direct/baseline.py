#!/usr/bin/env python3
"""Python/NumPy/SciPy baseline for the 6-language sparse direct & eigen benchmark.
Times pure in-process compute (assembly + solve + checksum), excluding Python/SciPy import overhead."""
import sys
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


def fold6_vec(h: int, arr: np.ndarray) -> int:
    x = np.asarray(arr, dtype=np.float64) * 1.0e6
    qs = np.trunc(np.where(x < 0.0, x - 0.5, x + 0.5)).astype(np.int64).tolist()
    for q in qs:
        h = (h * 65599 + q) & 0x7FFFFFFF
    return h


def poisson2d(nx: int, ny: int) -> sp.csr_matrix:
    t_x = sp.diags([-np.ones(nx - 1), 2.0 * np.ones(nx), -np.ones(nx - 1)], [-1, 0, 1], format="csr")
    t_y = sp.diags([-np.ones(ny - 1), 2.0 * np.ones(ny), -np.ones(ny - 1)], [-1, 0, 1], format="csr")
    return (sp.kron(t_x, sp.identity(ny, format="csr")) + sp.kron(sp.identity(nx, format="csr"), t_y)).tocsr()


def chol64() -> None:
    t0 = time.perf_counter()
    a = poisson2d(64, 64).tocsc()
    lu = spla.splu(a, permc_spec="MMD_AT_PLUS_A")
    idx = np.arange(4096, dtype=np.int64) * 37
    h = 0
    for r in range(20):
        b = 1.0 + 0.01 * ((idx + r * 17) % 193).astype(np.float64)
        x = lu.solve(b)
        h = fold6_vec(h, x)
    ms = (time.perf_counter() - t0) * 1000.0
    print(f"CHECK {h} {ms:.6f}")


def eig10k() -> None:
    t0 = time.perf_counter()
    a = poisson2d(100, 100)
    rng = np.random.default_rng(42)
    v0 = rng.standard_normal(10000)
    vals, _vecs = spla.eigsh(a, k=6, which="LA", tol=1e-11, ncv=34, v0=v0)
    vals = np.sort(vals)[::-1]
    h = fold6_vec(0, vals)
    ms = (time.perf_counter() - t0) * 1000.0
    print(f"CHECK {h} {ms:.6f}")


def svds2k() -> None:
    t0 = time.perf_counter()
    m, n, nnz = 2000, 1000, 40000
    rows = np.empty(nnz, dtype=np.int32)
    cols = np.empty(nnz, dtype=np.int32)
    vals = np.empty(nnz, dtype=np.float64)
    s = 12345
    mask = 0xFFFFFFFF
    scale = 1.1920928955078125e-7
    for k in range(nnz):
        s = (s * 1664525 + 1013904223) & mask
        rows[k] = (s >> 8) % m
        s = (s * 1664525 + 1013904223) & mask
        cols[k] = (s >> 8) % n
        s = (s * 1664525 + 1013904223) & mask
        vals[k] = (s >> 8) * scale - 1.0
    a = sp.coo_matrix((vals, (rows, cols)), shape=(m, n)).tocsr()
    rng = np.random.default_rng(42)
    v0 = rng.standard_normal(n)
    _u, sv, _vt = spla.svds(a, k=6, tol=1e-11, ncv=34, v0=v0)
    sv = np.sort(sv)[::-1]
    h = fold6_vec(0, sv)
    ms = (time.perf_counter() - t0) * 1000.0
    print(f"CHECK {h} {ms:.6f}")


def main() -> int:
    if len(sys.argv) != 2:
        return 2
    w = sys.argv[1]
    if w == "chol64":
        chol64()
    elif w == "eig10k":
        eig10k()
    elif w == "svds2k":
        svds2k()
    else:
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
