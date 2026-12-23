import json
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

D = sp.Matrix([[-2,1,0,0,0,0],
               [1,-2,1,0,0,0],
               [0,1,-2,1,0,0],
               [0,0,1,-2,1,1],
               [0,0,0,1,-2,0],
               [0,0,0,1,0,-2]])
h = sp.Rational(1,2)
a = sp.Matrix([h,0,h,0,h,0])
b = sp.Matrix([h,0,h,0,0,h])
Da = D*a
Db = D*b
assert D.det() == 4
assert Da == sp.Matrix([-1,1,-1,1,-1,0])
assert Db == sp.Matrix([-1,1,-1,1,0,-1])
assert all(x.is_integer for x in list(Da)+list(Db))
assert all(x.is_integer for x in list(2*a)+list(2*b))
# The three nonidentity coset representatives are not integral vectors.
assert any(not x.is_integer for x in a)
assert any(not x.is_integer for x in b)
assert any(not x.is_integer for x in a+b)

def q(x):
    return sp.expand((x.T*D*x)[0])

assert q(a) == sp.Rational(-3,2)
assert q(b) == sp.Rational(-3,2)
assert q(a+b) == -5
# Check all four values of the proposed isometry against the target q.
expected = {(0,0): sp.Integer(0), (1,0): h, (0,1): h, (1,1): sp.Integer(1)}
actual = {}
for eps,delta in expected:
    z = eps*a + delta*b
    value = q(z)
    assert ((value - expected[(eps,delta)])/2).is_integer
    actual[f'{eps}{delta}'] = str(value)
S = smith_normal_form(D)
assert list(S.diagonal()) == [1,1,1,1,2,2]
result = {
    'det': int(D.det()),
    'snf_diagonal': [int(x) for x in S.diagonal()],
    'Da': [int(x) for x in Da],
    'Db': [int(x) for x in Db],
    'q_values_before_reduction': actual,
}
print('RESULT: ' + json.dumps(result, sort_keys=True))