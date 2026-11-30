"""Arb (python-flint) enclosures of the Mellin-Barnes values used as references in the documents.

    pip install python-flint
    PYTHONPATH=src python external/arb/contour_certificate.py

Each line is a ball that contains N_eta(p; s/t); see geocusp.rigorous for the tail bound.
The squares are those of docs/GATE_6_CONTOUR.md section 12 D.
"""
from geocusp import feynman_contour as fc
from geocusp import rigorous

if __name__ == "__main__":
    first = fc.Contour(region="--", angle=1.1)
    second = fc.tuned_contour("--", 2.0)
    for label, p, eta, contour in (("weight 1", 0, "0.45", first), ("z^0.2", "0.2", "0.45", first),
                                   ("z^(0.1+0.4i)", ("0.1", "0.4"), "0.45", first), ("weight 1", 0, "0.3", second)):
        ratio = float(contour.s / contour.t)
        print(f"{label:14s} eta = {eta:5s} s/t = {ratio:.15f}   {rigorous.enclose_double_pole(p, eta, ratio).str(25)}")
