# Three new OEIS sequences — fields for the "Contribute a new sequence" form

All three searches returned "Sorry, but the terms do not match anything in the table" (19 Nov 2026).
Each program below was run and reproduces the data.

Checked 23 Nov 2026, after the A392517 review:
- DATA lengths, counting the ", " separators: sequence 1 is 122 characters, sequence 2 is 255, sequence 3 is 96. All are under 260.
- Comments written by the author when a sequence is first submitted need no signature. Leave the Author field to the system.
- Links are in alphabetical order by the first author's surname, with any b-file first.
- After all three have A-numbers, edit each draft to add the other two to CROSSREFS.
- Sequence 1 cites the version 1 DOI of the note. Swap in the version 2 DOI from the Zenodo page if you prefer it.

---

## Sequence 1: the threshold g0(n) (Gupta-O'Bryant Problem 4) -- submitted 23 Nov 2026 as A400044

**Name**
```
a(n) is the least g such that a g-Golomb ruler with g+n marks can have diameter g+2n-2.
```

**Data**
```
1, 1, 2, 4, 6, 8, 11, 14, 17, 20, 24, 28, 32, 36, 40, 45, 50, 55, 60, 65, 70, 76, 82, 88, 94, 100, 106, 112, 119, 126, 133
```

**Offset**
```
1
```

**Comments**
```
A g-Golomb ruler is a set of integers in which every positive difference occurs at most g times. Gupta and O'Bryant prove that such a ruler with g+n marks has diameter at least g+2n-2, and ask for the least g at which this is attained (their Problem 4).

The bound is attained for every g >= a(n) and for no smaller g (Williams). Thus a(n) is the first row g at which column n of A393905 equals g + 2n - 2.

A ruler attaining the bound is [0, M] with n-1 holes, M = g+2n-2. It is a g-Golomb ruler if and only if, for every d >= 1, the number of pairs of holes at distance d, plus the number of holes h < d, plus the number of holes h > M-d, is at most d-1.

a(1)-a(12) are from Gupta and O'Bryant. a(13)-a(31) are from Akwei; each is certified by an explicit ruler and the lower bound in the Formula section.

Conjecture: a(n) = PG(n-1) - 2n + 2 for all n >= 2 (see Formula).

For 3 <= n <= 12, a (a(n)-1)-Golomb ruler with a(n)-1+n marks has diameter a(n)+2n-2 (Akwei), so one step below the threshold the least diameter rises by exactly 1.
```

**Links**
```
John Akwei, <a href="https://doi.org/10.5281/zenodo.24369830">The threshold g_0(b) for g-Golomb rulers via padded LM rulers</a>, Zenodo, 2026.
Aditya Gupta and Kevin O'Bryant, <a href="https://arxiv.org/abs/2605.14229">Optimal Diameters of High Multiplicity g-Golomb Rulers</a>, arXiv:2605.14229 [math.CO], 2026.
Ariel Williams, <a href="https://doi.org/10.5281/zenodo.24259347">The sharp asymptotic diameter of linear-multiplicity rulers</a>, Zenodo, 2026.
Ariel Williams, <a href="https://doi.org/10.5281/zenodo.24362078">Closing the Gaps with the AW Schedules: The Exact Minimum Diameter of Linear-Multiplicity Rulers</a>, Zenodo, 2026.
```

**Formula**
```
a(n) <= A392517(n-1) + 1 for n >= 2 (Gupta and O'Bryant).
a(n) >= A392517(n-1) - 2n + 4 (Williams); a(n) >= A392517(n-1) - 2n + 5 for n >= 2 (Akwei).
a(n) ~ (2*sqrt(2)/3)*n^(3/2) (Williams).
a(n) >= PG(n-1) - 2n + 2, with equality for n <= 31, where PG(m) is the minimum over end gaps e0, e1 >= 1, (e0,e1) != (1,1), of e0 + e1 + (the sum of the m-1 smallest elements of the multiset in which each d >= 2 occurs d-1-[e0<d]-[e1<d] times) (Akwei).
```

**Example**
```
a(4) = 4: the 4-Golomb ruler {0, 1, 3, 5, 6, 8, 9, 10}, which is [0, 10] minus the holes {2, 4, 7}, has 8 = 4+4 marks and diameter 10 = 4 + 2*4 - 2. No 3-Golomb ruler with 7 marks has diameter 9.
```

**Program**
```
(Python)
def a(n):  # exhaustive search over hole sets
    m = n - 1
    def ok(M):
        def rec(start, H, cnt):
            if len(H) == m: return True
            for h in range(start, M - (m - len(H)) + 1):
                ds = [h - x for x in H] + list(range(h + 1, M + 1)) + list(range(M - h + 1, M + 1))
                for d in ds: cnt[d] += 1
                if all(cnt[d] <= d - 1 for d in ds) and rec(h + 1, H + [h], cnt): return True
                for d in ds: cnt[d] -= 1
            return False
        return rec(1, [], [0] * (M + 1))
    M = 2 * n - 1
    while not ok(M): M += 1
    return M - 2 * n + 2
print([a(n) for n in range(1, 10)])
```

**Crossrefs**
```
Cf. A003057, A392517, A393905.
```

**Keywords**
```
nonn,hard,more
```

---

## Sequence 2: LM rulers contained in [0, n) (Gupta-O'Bryant Problem 5, first part)

**Name**
```
Number of subsets of {0, 1, ..., n-1} in which every positive difference d occurs at most d-1 times.
```

**Data**
```
1, 2, 3, 5, 8, 12, 19, 30, 46, 71, 109, 167, 252, 384, 584, 884, 1325, 1987, 2983, 4467, 6656, 9901, 14688, 21784, 32244, 47529, 70040, 103038, 151365, 221945, 324435, 473847, 691326, 1007315, 1465738, 2128252, 3085396, 4467197, 6461702, 9336456, 13471255
```

**Offset**
```
0
```

**Comments**
```
These sets are the linear-multiplicity (LM) rulers of Gupta and O'Bryant; this sequence is the first part of their Problem 5. The empty set and the singletons are counted.

a(n) = A000045(n+2) for n <= 4, because the condition at d = 1 forbids adjacent elements; a(5) = 12 because {0, 2, 4} has the difference 2 twice.

Every subset of an LM ruler is an LM ruler. An LM ruler in {0, ..., n-1} has at most s elements, where s is the largest m with A392517(m) <= n-1, and s ~ (3n/(2*sqrt(2)))^(2/3). Hence log(a(n)) = n^(2/3 + o(1)).
```

**b-file upload** ("I want to upload a supporting file", tick "This is a b-file", file `b_LM_contained.txt` renamed to `bNNNNNN.txt` for the assigned A-number). Title box, with the bare tag:
```
John Akwei, <a>Table of n, a(n) for n = 0..53</a>
```

**Links** (the upload creates the b-file link, so do not repeat it here)
```
Aditya Gupta and Kevin O'Bryant, <a href="https://arxiv.org/abs/2605.14229">Optimal Diameters of High Multiplicity g-Golomb Rulers</a>, arXiv:2605.14229 [math.CO], 2026.
```

**Formula**
```
2^s <= a(n) <= Sum_{j=0..s} binomial(n, j), where s = max{m : A392517(m) <= n-1}.
```

**Example**
```
a(5) = 12: {}, {0}, {1}, {2}, {3}, {4}, {0,2}, {0,3}, {0,4}, {1,3}, {1,4}, {2,4}.
```

**Program**
```
(Python)
def a(n):
    def rec(start, pts, r):
        c = 1
        for x in range(start, n):
            ds = [x - p for p in pts]
            if all(r.get(d, 0) < d - 1 for d in ds):
                for d in ds: r[d] = r.get(d, 0) + 1
                c += rec(x + 1, pts + [x], r)
                for d in ds: r[d] -= 1
        return c
    return rec(0, [], {})
print([a(n) for n in range(21)])
```

**Crossrefs**
```
Cf. A000045, A392517, A393905, A400044.
```

**Keywords**
```
nonn
```

---

## Sequence 3: optimal LM rulers up to reflection (Gupta-O'Bryant Problem 5, second part)

**Name**
```
Number of LM rulers with n marks and least possible diameter A392517(n), up to translation and reflection.
```

**Data**
```
1, 1, 1, 2, 6, 16, 30, 210, 840, 2450, 3920, 45360, 283478, 1257729, 4053257, 6858404, 118853038
```

**Offset**
```
1
```

**Comments**
```
An LM ruler is a set of integers in which every positive difference d occurs at most d-1 times. This sequence is the second part of Problem 5 of Gupta and O'Bryant.

A392517(n) equals the sum of the first n-1 terms of A003057 (Williams), so the gaps between consecutive marks of an optimal ruler are exactly the first n-1 terms of A003057 in some order. a(n) counts the orderings that give an LM ruler, with an ordering and its reversal counted once.

For n <= 9 every ordering of these gaps gives an LM ruler. For 7 <= n <= 17 no optimal ruler is symmetric.
```

**Links**
```
Aditya Gupta and Kevin O'Bryant, <a href="https://arxiv.org/abs/2605.14229">Optimal Diameters of High Multiplicity g-Golomb Rulers</a>, arXiv:2605.14229 [math.CO], 2026.
Ariel Williams, <a href="https://doi.org/10.5281/zenodo.24362078">Closing the Gaps with the AW Schedules: The Exact Minimum Diameter of Linear-Multiplicity Rulers</a>, Zenodo, 2026.
```

**Example**
```
a(4) = 2: {0, 2, 5, 8} (gaps 2, 3, 3, or reversed 3, 3, 2) and {0, 3, 5, 8} (gaps 3, 2, 3).
```

**Program**
```
(Python)
from collections import Counter
def a(n):
    gaps, d = [], 2
    while len(gaps) < n - 1:
        gaps += [d] * min(d - 1, n - 1 - len(gaps)); d += 1
    left = Counter(gaps); tot = pal = 0; seq = []
    def rec(pts, r):
        nonlocal tot, pal
        if len(pts) == n:
            tot += 1; pal += seq == seq[::-1]; return
        for g in list(left):
            if left[g] == 0: continue
            x = pts[-1] + g; ds = [x - p for p in pts]
            if all(r.get(e, 0) < e - 1 for e in ds):
                for e in ds: r[e] = r.get(e, 0) + 1
                left[g] -= 1; seq.append(g); rec(pts + [x], r); seq.pop(); left[g] += 1
                for e in ds: r[e] -= 1
    rec([0], {})
    return (tot + pal) // 2
print([a(n) for n in range(1, 12)])
```

**Crossrefs**
```
Cf. A003057, A392517, A400044.
```

**Keywords**
```
nonn,hard,more
```

---

# Edits to existing entries (after the three new sequences have A-numbers)

## A392517 (wait until the 20 Nov edits are published)
CROSSREFS: add A400044 and the A-numbers of sequences 2 and 3.
LINKS (optional): change "Aditya Gupta, <a href=...2605.14229...>" to "Aditya Gupta and Kevin O'Bryant, ..." to match A395265.

## A393905
FORMULA: add
```
T(n,k) >= n + 2k - 2 (Gupta and O'Bryant), with equality if and only if n >= A400044(k) (Williams). - ~~~~
```
CROSSREFS: add A400044.

## A143824 (optional literature update)
FORMULA: keep every existing line and add
```
From ~~~~: (Start)
a(n) <= n^(1/2) + 0.98183*n^(1/4) + O(1) (Carter, Hunter, and O'Bryant).
a(n) <= n^(1/2) + 0.945*n^(1/4) + 0.447 for n >= 1 (Carter, O'Bryant, and Tao). (End)
```
LINKS: add, in alphabetical position after the Bloom line
```
Daniel Carter, Zach Hunter, and Kevin O'Bryant, <a href="https://arxiv.org/abs/2310.20032">On the diameter of finite Sidon sets</a>, arXiv:2310.20032, 2023; Acta Math. Hungar. 175 (2025), 108-126.
Daniel Carter, Kevin O'Bryant, and Terence Tao, <a href="https://arxiv.org/abs/2610.36207">On the diameter and distribution of Sidon sets</a>, arXiv:2610.36207, 2026.
```

## A393207, A170805
No edits. They were only near-misses in the term searches.
