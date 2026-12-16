
import numpy as np
from scipy.optimize import linprog

# 前36个变量为a[i,j]
# 后216个变量为t[i,j,k]
n = 36 + 216

c = np.zeros(n)
c[36:] = -1 / 216

A_ub = []
b_ub = []

for i in range(6):
    for j in range(6):
        for k in range(6):
            t = 36 + i * 36 + j * 6 + k

            for x, y, z in [
                (j, k, i),
                (i, k, j),
                (i, j, k)
            ]:
                row = np.zeros(n)

                # t <= a[x,y] * max(x+1,y+1)
                #      + (1-a[x,y]) * (z+1)

                row[t] = 1
                row[x * 6 + y] = z - max(x, y)

                A_ub.append(row)
                b_ub.append(z + 1)

# 保证 a[i,j] = a[j,i]
A_eq = []

for i in range(6):
    for j in range(i + 1, 6):
        row = np.zeros(n)
        row[i * 6 + j] = 1
        row[j * 6 + i] = -1
        A_eq.append(row)

result = linprog(
    c,
    A_ub=np.array(A_ub),
    b_ub=np.array(b_ub),
    A_eq=np.array(A_eq),
    b_eq=np.zeros(len(A_eq)),
    bounds=[(0, 1)] * 36 + [(1, 6)] * 216,
    method="highs"
)

if result.success:
    a = result.x[:36].reshape(6, 6)
    print(a)
    print(f"{-result.fun:.12f}")
else:
    print(result.message)