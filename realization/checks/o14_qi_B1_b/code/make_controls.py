# Positive controls for the pencil Singular scripts (run on the workstation after gen_pencil_sing.py and pencil.jl):
#  pen_5_6_control.sing: the first-pivot system over the degree-54 factor of Lambda (k = 5/6) must be NONEMPTY
#    (its points pass every one-end test except the reflected trace, see logs/pplace_5_6.log), and L(n) = 0;
#  pen_3_2_control.sing, pen_quad_control.sing: the pencil moments n = aA + P satisfy N(J^2 q) = 0 identically.
h = open("code/pen_5_6_rank2.sing").read(); h = h[:h.index("ideal I = KP + minor(M, 3);")]
cf = open("work/pencil_5_6_factors.txt").read().split()[1:]
g = " + ".join(f"({c})*a^{d}" for d, c in enumerate(cf))
lcheck = 'print("CONTROL: L(n) = 4n6-(9+6k)n5+(5+15k)n4-10k n3 reduces to 0 mod KP: " + string(reduce(4*n6 - (9+6*k)*n5 + (5+15*k)*n4 - 10*k*n3, KP) == 0));\n'
open("code/pen_5_6_control.sing", "w").write(h + f"""ideal I = KP + ideal({g}, Efull, P0s, Q0s);
I = sat1(I, ideal(gd0));
report(I, "CONTROL: first pivot over the degree-54 factor (5/6), guards saturated; expected NONEMPTY");
""" + lcheck + "quit;\n")
for case in ("3_2", "quad"):
    h2 = open(f"code/pen_{case}_rank2.sing").read(); h2 = h2[:h2.index("ideal I = KP + minor(M, 3);")]
    open(f"code/pen_{case}_control.sing", "w").write(h2 + lcheck + "quit;\n")
print("ok")
