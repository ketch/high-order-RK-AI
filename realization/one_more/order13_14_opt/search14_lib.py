def fix(de):
    """interval that contains exactly one of two partners x, y with (1-x)(1-y) + de xy = 0"""
    return sorted([1/(1+abs(de)**.5),1/(1-abs(de)**.5)]) if de<0 else [0.,1.]
