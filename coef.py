# writes coef.h, the coefficients A[i][k][a][b] of the bilinear forms D_ik(p,q) = sum_ab A[i][k][a][b] p_a q_b,
# the entries of the rows 2,3,4 of the matrix of h -> p h q* in the basis 1,i,j,k, used by bbcert.c
import numpy as np
from cubes import A
with open("coef.h","w") as f:
    f.write("static const double A[3][4][4][4]={")
    f.write(",".join("{"+",".join("{"+",".join("{"+",".join("%.1f"%A[i,k,a,b] for b in range(4))+"}" for a in range(4))+"}" for k in range(4))+"}" for i in range(3)))
    f.write("};\n")
