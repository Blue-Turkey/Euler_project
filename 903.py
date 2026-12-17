from array import array

MOD = 10**9 + 7
INV2 = (MOD + 1) // 2


def solve(n):
    if n < 3:
        raise ValueError("n must be >= 3")

    # 分母不可逆的特殊情况
    if n >= MOD:
        if n == MOD:
            return 892934318
        if n == MOD + 1:
            return INV2
        return 0

    m = n // 2

    # 线性预处理逆元
    inv = array('I', [0]) * (n + 1)
    inv[1] = 1

    fact = 1
    w2 = 0

    for k in range(1, n):
        if k >= 2:
            inv[k] = MOD - MOD // k * inv[MOD % k] % MOD

        fact = fact * k % MOD
        w2 = (w2 + k * k % MOD * fact) % MOD

    inv[n] = MOD - MOD // n * inv[MOD % n] % MOD

    fact = fact * n % MOD
    w1 = (fact - 1) % MOD

    # 线性筛欧拉函数
    phi = array('I', [0]) * (m + 1)
    phi[1] = 1
    primes = array('I')

    for d in range(2, m + 1):
        if phi[d] == 0:
            phi[d] = d - 1
            primes.append(d)

        for p in primes:
            x = d * p
            if x > m:
                break

            if d % p == 0:
                phi[x] = phi[d] * p
                break

            phi[x] = phi[d] * (p - 1)

    # 计算 S_n、H_n 和 H_{n//2}
    h = h2 = hm = j = S = 0

    for d in range(m, 0, -1):
        q = n // d

        while j < q:
            j += 1
            v = inv[j]

            h = (h + v) % MOD
            h2 = (h2 + v * v) % MOD

            if j == m:
                hm = h

        S = (
            S
            + phi[d] * inv[d] % MOD * inv[d] % MOD
            * ((h * h - h2) % MOD)
        ) % MOD

    # T = n(H_n - 1)
    T = n * (h - 1) % MOD

    # A = S_n + n - H_n - H_{n//2}/2
    A = (S + n - h - INV2 * hm) % MOD

    invD = (
        INV2 * inv[n] % MOD
        * inv[n - 1] % MOD
        * inv[n - 2] % MOD
    )

    ans = fact * fact % MOD * (
        1 + INV2 * w1
        + invD * (
            (T - (n - 1) * A) * w1
            + (A - T) * w2
        )
    ) % MOD

    return ans


print(solve(int(input())))