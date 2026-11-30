"""stress property check shared with gen_stress.py"""
def stress_ok(items):
    A0, B0 = items[0]; Y0 = A0 | B0; T0 = A0 & B0
    return all(not ((A & B) & Y0 & ~T0) for A, B in items[1:])
