/* Checker A: does FLINT's _nf_elem_invertible_check detect zero divisors when the defining polynomial is squarefree
   but reducible (as in exact.cpp, which calls nf_init on C(a0,D) without an irreducibility test)?
   Tests the generic case (degree > 2) and prints 1 = invertible, 0 = not invertible. */
#include <stdio.h>
#include <flint/fmpq_poly.h>
#include <flint/nf.h>
#include <flint/nf_elem.h>

static void test(const char *defpol, const char *elem, int expect)
{
    fmpq_poly_t pol, e; nf_t nf; nf_elem_t a, b, prod;
    fmpq_poly_init(pol); fmpq_poly_init(e);
    fmpq_poly_set_str(pol, defpol); fmpq_poly_set_str(e, elem);
    nf_init(nf, pol);
    nf_elem_init(a, nf); nf_elem_init(b, nf); nf_elem_init(prod, nf);
    nf_elem_set_fmpq_poly(a, e, nf);
    int r = _nf_elem_invertible_check(a, nf);
    int ok = (r != 0) == expect;
    if (r) { nf_elem_inv(b, a, nf); nf_elem_mul(prod, a, b, nf); ok = ok && nf_elem_is_one(prod, nf); }
    printf("pol [%s] elem [%s]: invertible_check %d (expected %d)%s %s\n", defpol, elem, r, expect,
           r ? (nf_elem_is_one(prod, nf) ? ", a*inv(a) = 1" : ", a*inv(a) != 1") : "", ok ? "OK" : "WRONG");
    nf_elem_clear(a, nf); nf_elem_clear(b, nf); nf_elem_clear(prod, nf); nf_clear(nf);
    fmpq_poly_clear(pol); fmpq_poly_clear(e);
}

int main(void)
{
    /* (D^2-1)(D^2-2)(D-3) = D^5 - 3D^4 - 3D^3 + 9D^2 + 2D - 6: squarefree, reducible */
    const char *p5 = "6  -6 2 9 -3 -3 1";
    test(p5, "2  -1 1", 0);          /* D - 1: zero divisor */
    test(p5, "3  -2 0 1", 0);        /* D^2 - 2: zero divisor */
    test(p5, "2  -3 1", 0);          /* D - 3 */
    test(p5, "2  5 1", 1);           /* D + 5: unit */
    test(p5, "3  1 1 1", 1);         /* D^2 + D + 1: unit */
    /* product of two irreducible quartics, degree 8 */
    const char *p8 = "9  -2 0 0 0 -1 0 0 0 1"; /* (D^4-2)(D^4+1) = D^8 - D^4 - 2 */
    test(p8, "5  -2 0 0 0 1", 0);    /* D^4 - 2 */
    test(p8, "5  3 0 0 0 1", 1);     /* D^4 + 3 */
    return 0;
}
