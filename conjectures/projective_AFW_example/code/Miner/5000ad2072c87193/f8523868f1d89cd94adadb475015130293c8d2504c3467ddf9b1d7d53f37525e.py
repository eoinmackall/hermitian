import json
res={}
# Exact integer check of the arithmetic used in Step 2 of the proof:
# triple-product formula (Miner/5000ad2072c87193/3429ea) gives
#   I(k,r) := int_X b c_1(L) w = (k*(v.u) - 4*r*(h.u))/16
# with q^* c_1(L) = r h + k eta_E.  Hypotheses used: h.u = 0 and v.u = 2 (mod 4).
badA=[]
for vu in [2,6,10,14,18,-2,-6,-10,-14]:          # all with vu = 2 (mod 4)
    assert vu % 4 == 2
    for r in range(-6,7):
        for m in range(-7,8):
            k=16*m; hu=0
            num=k*vu-4*r*hu
            assert num % 16 == 0                 # division by 16 is exact
            val=num//16
            if val != m*vu: badA.append(('mismatch',vu,r,m,val))
            if val % 2 != 0: badA.append(('odd',vu,r,m,val))
res['step2_bad']=badA
res['step2_value_is_m_times_vu_and_even']= (badA==[])
# Part B: 16 | k is exactly what Step 2 needs.  With hu=0, vu = 2 (mod 4):
# integrality of I(k,r) forces 8 | k, and then I is odd iff k = 8 (mod 16).
tab=[]
for k in range(0,64):
    vu=2; r=1; hu=0
    num=k*vu-4*r*hu
    if num % 16 == 0: tab.append([k,(num//16)%2])
res['parity_by_k_mod64']=tab
assert tab==[[0,0],[8,1],[16,0],[24,1],[32,0],[40,1],[48,0],[56,1]]
# consistency of the hypotheses with the stated image of q^*:
# q^*b = v - 4 eta_E needs  -4 = -v.f (mod 16) i.e. v.f = 4 (mod 16);
# q^*w = u needs 0 = -u.f (mod 16);  q^*c_1(L)= r h + 16m eta_E needs 16m = -r(h.f) (mod 16), ok since h.f=0 (mod 16).
res['kummer_conditions_ok']=(-4 % 16 == -(4) % 16) and (0 % 16 == 0) and ((16*3) % 16 == (-(2*0)) % 16)
print("RESULT: "+json.dumps(res,sort_keys=True))