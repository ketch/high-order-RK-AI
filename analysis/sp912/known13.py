"""Loaders for known 13-stage order-9 methods, returned as float64 (A, b) full tableaux.
known13() -> dict name -> (A, b)
"""
import os, json
import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")


def load_txt(path, s=13):
    A = np.zeros((s, s)); b = np.zeros(s)
    for line in open(path):
        t = line.split()
        if not t or t[0].startswith("#"):
            continue
        if t[0] == "a":
            A[int(t[1]) - 1, int(t[2]) - 1] = float(t[3])
        elif t[0] == "b":
            b[int(t[1]) - 1] = float(t[2])
    return A, b


def load_moenius_emb(k, s=13):
    d = json.load(open(os.path.join(ROOT, "data", "moenius13_order9_16_embeddings.json")))
    co = d["embeddings"][k]["coefficients"]
    A = np.zeros((s, s)); b = np.zeros(s)
    for key, v in co.items():
        if key[0] == "a":
            i, j = map(int, key[1:].split(","))
            A[i - 1, j - 1] = float(v)
        else:
            b[int(key[1:]) - 1] = float(v)
    return A, b


def known13():
    out = {}
    out["khashin"] = load_txt(os.path.join(ROOT, "data", "khashin13_order9_refined_S1.txt"))
    for k in range(16):
        out[f"moenius{k}"] = load_moenius_emb(k)
    sol = os.path.join(ROOT, "search", "solutions")
    for f in sorted(os.listdir(sol)):
        if f.startswith("s13_p9") and f.endswith(".txt"):
            out[f[:-4]] = load_txt(os.path.join(sol, f))
    return out
