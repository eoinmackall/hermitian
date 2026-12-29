import json
import sympy as sp

A = sp.Matrix([[0,4],[4,-4]])
B = sp.Matrix([[-4,0,0,-2],[0,-4,0,-2],[0,0,4,2],[-2,-2,2,0]])
Lambda = sp.diag(A,B)
U = lambda n: sp.Matrix([[0,n],[n,0]])
D = sp.diag(U(8),U(4),U(2))
det_A = int(A.det())
det_B = int(B.det())
det_Lambda = int(Lambda.det())
det_D = int(D.det())
assert det_A == -16
assert det_B == 64
assert det_Lambda == det_A * det_B == -1024
assert det_D == (-8**2)*(-4**2)*(-2**2) == -4096
assert det_Lambda != det_D
print("RESULT: " + json.dumps({"det_A":det_A,"det_B":det_B,"det_Lambda":det_Lambda,"det_U8_U4_U2":det_D}, sort_keys=True))