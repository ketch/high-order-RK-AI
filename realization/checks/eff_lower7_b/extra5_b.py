"""Print the degree-5 functionals constant on the orbit of (.) and the abelian ones (trees in nested-tuple form,
() = one vertex; phi(X) = sum_t phi_t X(t))."""
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    import orbit_b
from orbit_b import ann_orb, ann_ab, TL
cols, B = ann_orb[5]
def show(phi):
    return " + ".join(f"({c})*X{TL[cols[i]]}" for i, c in enumerate(phi) if c != 0)
print("orbit-constant, degree 5:"); [print("  ", show(p)) for p in B]
cols, B = ann_ab[5]
print("abelian, degree 5:"); [print("  ", show(p)) for p in B]
