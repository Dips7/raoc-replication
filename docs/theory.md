# Theoretical Foundations: Revision-Aware Adaptive Conformal Inference (RA-ACI)

**Status (revised 4 Dec 2026):** Lemmas 1–2, Theorem 1, Proposition 2, Proposition 3 (feedback deficit), Theorem 2 (per-target step sizes) and Corollary 1 (groups) have complete proofs. Proposition 5 (stale-miss overshoot) has a complete proof (4 Dec 2026). Proposition 4 (lower bound) has a proof sketch plus numerical verification (`tests/test_raoc.py::test_lower_bound_proposition4`). Theorem 1, Theorem 2, Corollary 1 and the Proposition 2 identity are also checked numerically at every horizon in the test suite. Setup assumes one target issued per period; several targets per period (e.g., SPF horizons 0 and 1) are handled by separate α-states per horizon, each covered by Theorem 1.

---

## 1. Problem Setup and Notation

Consider discrete time $s = 1, 2, \dots, S$. At each issue time $t \ge 1$, a forecaster produces a prediction interval
$$C_t = C(x_t; \alpha_t) \subseteq \mathbb{R}$$
for a scalar target $Y_t$, parameterized by an adaptive miscoverage level $\alpha_t \in \mathbb{R}$. We adopt the standard ACI endpoint convention:
$$\alpha_t \le 0 \implies C_t = \mathbb{R}, \qquad \alpha_t \ge 1 \implies C_t = \emptyset.$$

Each target $Y_t$ is published sequentially in $K \ge 1$ vintages $Y_t^{(1)}, Y_t^{(2)}, \dots, Y_t^{(K)}$ at release times
$$s_{t,k} = t + d_k, \qquad 0 < d_1 < d_2 < \dots < d_K,$$
where $d_k \in \mathbb{N}$ are fixed integer release lags. We call $Y_t^{(1)}$ the **first release** and $Y_t^{(K)}$ the **mature (final) target**. The remaining revision at vintage $k$ is $R_t^{(k)} := Y_t^{(K)} - Y_t^{(k)}$.

Because $C_t$ is fixed once issued at time $t$, each release $(t, k)$ determines a binary miscoverage indicator
$$M_t^{(k)} := \mathbf{1}\{Y_t^{(k)} \notin C_t\} \in \{0, 1\}.$$
By the endpoint convention, $\alpha_t \le 0 \implies M_t^{(k)} = 0$ for all $k$, and $\alpha_t \ge 1 \implies M_t^{(k)} = 1$ for all $k$.

At time $s$, let $\mathcal{E}_s := \{(t, k) : t \ge 1,\; 1 \le k \le K,\; t + d_k = s\}$ denote the set of release events arriving at time $s$.

### 1.1 The RA-ACI Recursion

Fix a target miscoverage level $\alpha^* \in (0, 1)$, a step size $\gamma > 0$, and an initial state $\alpha_1 \in [0, 1]$. At each time $s = 1, 2, \dots, S$, RA-ACI updates $\alpha_s$ to $\alpha_{s+1}$ via
$$\alpha_{s+1} = \alpha_s + \sum_{(t, k) \in \mathcal{E}_s} \Delta_{t,k},$$
where the increment for event $(t, k)$ is
$$\Delta_{t,k} := \begin{cases} \gamma\big(\alpha^* - M_t^{(1)}\big), & \text{if } k = 1, \\[4pt] -\gamma\big(M_t^{(k)} - M_t^{(k-1)}\big), & \text{if } k \ge 2. \end{cases}$$

When $K = 1$, RA-ACI reduces identically to delayed ACI on a single release at lag $d_1$ (El Halabi & Brandt, 2026, `arXiv:2609.07251`). When $K \ge 2$, the term $-\gamma(M_t^{(k)} - M_t^{(k-1)})$ is a **retroactive correction** that is non-zero if and only if the revision from vintage $k-1$ to vintage $k$ crosses the boundary of $C_t$.

---

## 2. Main Result: Deterministic Final-Vintage Coverage (Theorem 1)

At horizon $S$, partition all issued targets $t \ge 1$ with at least one release by time $S$ into:
- **Matured targets:** $\mathcal{M}_S := \{t \ge 1 : t + d_K \le S\}$, with count $N_S := |\mathcal{M}_S|$.
- **Pending (in-flight) targets:** $\mathcal{P}_S := \{t \ge 1 : t + d_1 \le S < t + d_K\}$.

For each $t \in \mathcal{P}_S$, let $k(t, S) := \max\{k \in \{1, \dots, K-1\} : t + d_k \le S\}$ be its latest vintage released by time $S$.

### Lemma 1 (Telescoping Decomposition)
For any target $t \ge 1$ and any stage $r \in \{1, \dots, K\}$,
$$\sum_{k=1}^{r} \Delta_{t,k} = \gamma\big(\alpha^* - M_t^{(r)}\big).$$
Consequently, for every $S \ge 1$,
$$\alpha_{S+1} - \alpha_1 = \gamma \sum_{t \in \mathcal{M}_S} \big(\alpha^* - M_t^{(K)}\big) + \gamma \sum_{t \in \mathcal{P}_S} \big(\alpha^* - M_t^{(k(t,S))}\big).$$

**Proof.** Expanding the telescoping sum gives
$$\sum_{k=1}^{r} \Delta_{t,k} = \gamma(\alpha^* - M_t^{(1)}) - \gamma \sum_{k=2}^{r} \big(M_t^{(k)} - M_t^{(k-1)}\big) = \gamma(\alpha^* - M_t^{(1)}) - \gamma\big(M_t^{(r)} - M_t^{(1)}\big) = \gamma(\alpha^* - M_t^{(r)}).$$
Summing $\alpha_{s+1} - \alpha_s$ over $s = 1, \dots, S$ groups all events $(t,k)$ with $t + d_k \le S$ by target $t$. Each $t \in \mathcal{M}_S$ has all $k = 1, \dots, K$ released by $S$, contributing $\gamma(\alpha^* - M_t^{(K)})$. Each $t \in \mathcal{P}_S$ has $k = 1, \dots, k(t, S)$ released by $S$, contributing $\gamma(\alpha^* - M_t^{(k(t,S))})$. Targets with $t + d_1 > S$ contribute $0$. $\square$

---

### Lemma 2 (Boundedness of $\alpha_s$)
Suppose $\alpha_1 \in [0, 1]$. Then for all $s \ge 1$,
$$-\gamma(d_K + 1) \le \alpha_s \le 1 + \gamma(d_K + 1).$$
*(Note: This bound is independent of $K$ and of the maximum number of events per period $m$.)*

**Proof.** We prove the upper bound; the lower bound is symmetric.

Fix any $s \ge 1$. If $\alpha_s \le 1$, the upper bound holds trivially. Otherwise, $\alpha_s > 1$. Since $\alpha_1 \le 1$, there exists a last time $s_0 \in \{1, \dots, s-1\}$ such that $\alpha_{s_0} \le 1$ and $\alpha_u > 1$ for all $u \in \{s_0 + 1, \dots, s\}$.

Write the net change from $s_0$ to $s$ grouped by target $t$:
$$\alpha_s - \alpha_{s_0} = \sum_{u = s_0}^{s - 1} \sum_{(t, k) \in \mathcal{E}_u} \Delta_{t,k} = \sum_{t \ge 1} \sum_{\substack{1 \le k \le K \\ s_0 \le t + d_k \le s - 1}} \Delta_{t,k}.$$

Partition the targets $t$ that have at least one event in $[s_0, s - 1]$ into two sets:
1. **Targets issued after $s_0$ ($t \ge s_0 + 1$):** Since $\alpha_t > 1$, the endpoint convention gives $C_t = \emptyset$, so $M_t^{(k)} = 1$ for all $k \in \{1, \dots, K\}$. Thus $\Delta_{t,1} = \gamma(\alpha^* - 1) < 0$ and $\Delta_{t,k} = -\gamma(1 - 1) = 0$ for all $k \ge 2$. Every such target contributes $\le 0$ to $\alpha_s - \alpha_{s_0}$.
2. **Targets issued at or before $s_0$ ($t \le s_0$):** Any such target with an event in $[s_0, s - 1]$ must satisfy $t + d_K \ge s_0$, so $t \in \{s_0 - d_K, \dots, s_0\}$ (at most $d_K + 1$ targets). For each such target $t$, let $k_1 = \min\{k : t + d_k \ge s_0\}$ and $k_2 = \max\{k : t + d_k \le s - 1\}$.
   - If $k_1 = 1$, Lemma 1 gives $\sum_{k=1}^{k_2} \Delta_{t,k} = \gamma(\alpha^* - M_t^{(k_2)}) \le \gamma \alpha^* < \gamma$.
   - If $k_1 \ge 2$, telescoping gives $\sum_{k=k_1}^{k_2} \Delta_{t,k} = -\gamma(M_t^{(k_2)} - M_t^{(k_1 - 1)}) \le \gamma$, since $M_t^{(k_1 - 1)}, M_t^{(k_2)} \in \{0, 1\}$.

Therefore, each of the at most $d_K + 1$ targets with $t \le s_0$ contributes at most $\gamma$, and all targets with $t \ge s_0 + 1$ contribute $\le 0$. Hence
$$\alpha_s \le \alpha_{s_0} + \gamma(d_K + 1) \le 1 + \gamma(d_K + 1).$$

For the **lower bound**, if $\alpha_s < 0$, let $s_0 \in \{1, \dots, s-1\}$ be the last time with $\alpha_{s_0} \ge 0$. Any target with $t \ge s_0 + 1$ has $\alpha_t < 0 \implies C_t = \mathbb{R} \implies M_t^{(k)} = 0$ for all $k$, so $\Delta_{t,1} = \gamma\alpha^* > 0$ and $\Delta_{t,k} = 0$ for $k \ge 2$ (contributing $\ge 0$). Each of the at most $d_K + 1$ targets with $t \in \{s_0 - d_K, \dots, s_0\}$ contributes at least $\min\{-\gamma(1 - \alpha^*), -\gamma\} = -\gamma$. Thus $\alpha_s \ge 0 - \gamma(d_K + 1) = -\gamma(d_K + 1)$. $\square$

---

### Theorem 1 (Deterministic Final-Vintage Coverage Guarantee)
For any sequence of forecasts, data realizations, and $K$-stage revisions, if $\alpha_1 \in [0, 1]$ and $\gamma > 0$, then for every $S$ with $N_S \ge 1$,
$$\left| \frac{1}{N_S} \sum_{t \in \mathcal{M}_S} M_t^{(K)} - \alpha^* \right| \le \frac{1 + \gamma(2d_K + 1)}{\gamma N_S} = \frac{1}{\gamma N_S} + \frac{2d_K + 1}{N_S}.$$

**Proof.** Rearranging Lemma 1 gives
$$\left| \gamma \sum_{t \in \mathcal{M}_S} \big(\alpha^* - M_t^{(K)}\big) \right| \le |\alpha_{S+1} - \alpha_1| + \left| \gamma \sum_{t \in \mathcal{P}_S} \big(\alpha^* - M_t^{(k(t,S))}\big) \right|.$$
By Lemma 2 and $\alpha_1 \in [0, 1]$, we have $|\alpha_{S+1} - \alpha_1| \le 1 + \gamma(d_K + 1)$.
For the pending set $\mathcal{P}_S = \{t \ge 1 : S - d_K < t \le S - d_1\}$, there are at most $d_K - d_1 \le d_K - 1$ targets (since $d_1 \ge 1$), and $|\alpha^* - M_t^{(k(t,S))}| \le \max(\alpha^*, 1 - \alpha^*) < 1$ for each. Thus
$$\left| \gamma \sum_{t \in \mathcal{P}_S} \big(\alpha^* - M_t^{(k(t,S))}\big) \right| \le \gamma(d_K - d_1) \le \gamma d_K.$$
Summing both bounds and dividing by $\gamma N_S$ yields
$$\left| \frac{1}{N_S} \sum_{t \in \mathcal{M}_S} M_t^{(K)} - \alpha^* \right| \le \frac{1 + \gamma(d_K + 1) + \gamma(d_K - d_1)}{\gamma N_S} \le \frac{1}{\gamma N_S} + \frac{2d_K + 1}{N_S}. \quad \square$$

**Remark.** The bound vanishes at rate $O(1/(\gamma N_S) + d_K / N_S)$ regardless of $K$ (how many intermediate revisions occur) and regardless of the base nonconformity score used to construct $C(x_t; \alpha_t)$.

**Remark (parity, not superiority).** Delayed ACI that updates only on the mature label is the $K=1$ case with lag $d_K$, so Theorem 1 gives it a bound of the same order. Theorem 1 therefore shows that using provisional releases *costs nothing* in long-run final-vintage coverage; the advantage of RA-ACI is in how quickly the update signal reflects new misses, which is Proposition 3. Proposition 4 shows the $d_K/N_S$ term cannot be removed.

---

## 3. Cost of Naive Alternatives and Reaction Speed

### Proposition 2 (Exact Final-Vintage Miscoverage of First-Release ACI)
Let $\tilde{\alpha}_s$ be updated by standard (delayed-by-$d_1$) ACI using only first releases $M_t^{(1)}$ (with no retroactive corrections), yielding intervals $\tilde{C}_t = [\tilde{L}_t, \tilde{U}_t]$ and indicators $\tilde{M}_t^{(k)} = \mathbf{1}\{Y_t^{(k)} \notin \tilde{C}_t\}$. Then:
1. **(Exact decomposition)** For every $S$ with $N_S \ge 1$,
   $$\frac{1}{N_S} \sum_{t \in \mathcal{M}_S} \tilde{M}_t^{(K)} = \alpha^* + \frac{1}{N_S} \sum_{t \in \mathcal{M}_S} \big(\tilde{M}_t^{(K)} - \tilde{M}_t^{(1)}\big) + \delta_S, \qquad |\delta_S| \le \frac{1}{\gamma N_S} + \frac{2d_1 + 1}{N_S}.$$
2. **(Bounded-density bound)** If, conditional on $(\tilde{C}_t, R_t^{(1)})$, the first release $Y_t^{(1)}$ has a conditional Lebesgue density bounded by $f_{\max} < \infty$ in a neighborhood of $\{\tilde{L}_t, \tilde{U}_t\}$, then
   $$\mathbb{E}\big|\tilde{M}_t^{(K)} - \tilde{M}_t^{(1)}\big| \le 2 f_{\max}\, \mathbb{E}\big|R_t^{(1)}\big|.$$

**Proof.**
1. First-release ACI is RA-ACI with a single vintage released at lag $d_1$. Apply Theorem 1 (with $K = 1$, $d_K$ replaced by $d_1$) at the earlier horizon $S' := S - (d_K - d_1)$. Its matured set is $\{t : t + d_1 \le S'\} = \{t : t + d_K \le S\} = \mathcal{M}_S$, so the same $N_S$ targets appear and $\big|\frac{1}{N_S}\sum_{t \in \mathcal{M}_S} \tilde{M}_t^{(1)} - \alpha^*\big| \le \frac{1}{\gamma N_S} + \frac{2d_1 + 1}{N_S}$. Writing $\tilde{M}_t^{(K)} = \tilde{M}_t^{(1)} + (\tilde{M}_t^{(K)} - \tilde{M}_t^{(1)})$ yields the identity.
2. Fix $(\tilde{C}_t, R_t^{(1)})$ with $\tilde{C}_t = [\tilde{L}_t, \tilde{U}_t]$ and $R = R_t^{(1)} = Y_t^{(K)} - Y_t^{(1)}$. A boundary crossing $\tilde{M}_t^{(K)} \ne \tilde{M}_t^{(1)}$ occurs only if $Y_t^{(1)}$ and $Y_t^{(1)} + R$ lie on opposite sides of $\tilde{L}_t$ or $\tilde{U}_t$:
   - Crossing $\tilde{L}_t$ requires $Y_t^{(1)} \in [\tilde{L}_t - R, \tilde{L}_t)$ if $R > 0$, or $Y_t^{(1)} \in [\tilde{L}_t, \tilde{L}_t - R)$ if $R < 0$; in either case, an interval of Lebesgue measure $|R|$.
   - Crossing $\tilde{U}_t$ similarly restricts $Y_t^{(1)}$ to an interval of Lebesgue measure $|R|$.
   By a union bound and the conditional density bound $f_{\max}$, $\mathbb{P}(\tilde{M}_t^{(K)} \ne \tilde{M}_t^{(1)} \mid \tilde{C}_t, R_t^{(1)}) \le 2 f_{\max} |R_t^{(1)}|$. Taking expectations gives the result. $\square$

**Remark (sign of the gap: news vs noise).** The identity says the final-vintage gap equals the net boundary-crossing rate, whose sign depends on the revision type. Under *news* revisions ($R^{(1)} \perp Y^{(1)}$) the mature value is more dispersed than the first release, so intervals calibrated on first releases are too narrow and **undercover** the final value. Under *noise* revisions ($R^{(1)} \perp Y^{(K)}$) the first release is the more dispersed one, so such intervals are too wide and **overcover**. Both directions appear in the synthetic study (first-release ACI final coverage 0.76–0.89 under news, 0.90–0.95 under noise, growing with revision size).

**Corollary (any vintage).** The argument in part 2 applies verbatim to any pair of vintages: under the same density condition for $Y_t^{(k)}$, $\mathbb{P}(M_t^{(K)} \ne M_t^{(k)}) \le 2 f_{\max}\, \mathbb{E}|R_t^{(k)}|$ for every $k$ and every interval rule.

---

### Proposition 3 (Feedback Deficit Relative to an Oracle)
Fix any realised sequence of issued intervals $\{C_t\}$ and labels. At horizon $S$ compare three cumulative update signals computed on these **same** intervals:
- **Oracle** (infeasible; sees $Y_t^{(K)}$ at time $t + d_1$): $O_S := \gamma \sum_{t:\, t + d_1 \le S} (\alpha^* - M_t^{(K)})$.
- **RA-ACI:** $A_S := \alpha_{S+1} - \alpha_1$ (Lemma 1).
- **Mature-only (delayed) ACI:** $D_S := \gamma \sum_{t \in \mathcal{M}_S} (\alpha^* - M_t^{(K)})$.

Then, exactly,
$$O_S - A_S = \gamma \sum_{t \in \mathcal{P}_S} \big(M_t^{(k(t,S))} - M_t^{(K)}\big), \qquad O_S - D_S = \gamma \sum_{t \in \mathcal{P}_S} \big(\alpha^* - M_t^{(K)}\big).$$
Consequently:
1. $|O_S - A_S| \le \gamma \cdot \#\{t \in \mathcal{P}_S : M_t^{(k(t,S))} \ne M_t^{(K)}\}$, the number of pending targets whose remaining revisions will still cross the interval boundary.
2. If each $Y_t^{(k)}$ satisfies the density condition of Proposition 2 (Corollary, any vintage), then $\mathbb{E}|O_S - A_S| \le 2\gamma f_{\max} \sum_{t \in \mathcal{P}_S} \mathbb{E}|R_t^{(k(t,S))}| \le 2\gamma f_{\max} (d_K - d_1) \max_k \mathbb{E}|R^{(k)}|$.
3. In contrast, $|O_S - D_S| = \gamma(1 - \alpha^*)|\mathcal{P}_S| = \gamma(1-\alpha^*)(d_K - d_1)$ whenever every pending target misses (a shock), irrespective of revision size.

**Proof.** By Lemma 1, $A_S = \gamma\sum_{\mathcal{M}_S}(\alpha^* - M_t^{(K)}) + \gamma\sum_{\mathcal{P}_S}(\alpha^* - M_t^{(k(t,S))})$, and the oracle's set $\{t : t + d_1 \le S\}$ is $\mathcal{M}_S \cup \mathcal{P}_S$. Subtracting gives both identities. Item 1 follows because each summand is in $\{-1, 0, 1\}$ and is non-zero only on a crossing. Item 2 follows from the Corollary to Proposition 2 and $|\mathcal{P}_S| = d_K - d_1$. Item 3 is direct substitution. $\square$

**Interpretation.** RA-ACI's signal lags the oracle only through revisions that cross the boundary, a quantity controlled by revision size; delayed ACI's signal lags by the full miss count of the $d_K - d_1$ in-flight targets, which is largest exactly in shocks. **Caveat:** this compares update signals on a common interval path, not the trajectories the methods would generate (those depend on their own past intervals). Trajectory-level speed is evaluated empirically (post-shift excess miscoverage).

**Remark (stylised head start).** If misses persist after a level shift at $\tau$, RA-ACI receives post-shift feedback from $\tau + d_1$ while delayed ACI receives none until $\tau + d_K$, a head start of $d_K - d_1$ periods. This is an illustration under an assumed miss pattern, not a theorem.

---

## 4. Extensions

### Theorem 2 (Per-Target Step Sizes)
Let each target $t$ carry its own step size $\gamma_t > 0$, fixed at issue time, with $(\gamma_t)$ non-increasing, and let every increment caused by target $t$ use $\gamma_t$:
$\Delta_{t,1} = \gamma_t(\alpha^* - M_t^{(1)})$ and $\Delta_{t,k} = -\gamma_t(M_t^{(k)} - M_t^{(k-1)})$ for $k \ge 2$. Write $\bar\gamma := \gamma_1 = \max_t \gamma_t$. Then for every $N \ge 1$ (with targets indexed so that the matured set at horizon $N + d_K$ is $\{1, \dots, N\}$),
$$\left|\frac{1}{N}\sum_{t=1}^{N} M_t^{(K)} - \alpha^*\right| \le \frac{2B}{N\,\gamma_N}, \qquad B := 1 + \bar\gamma(d_K + 1) + \bar\gamma(d_K - d_1).$$
In particular, $\gamma_t = \gamma_0 (1 + t/t_0)^{-p}$ with $p \in (0,1)$ gives a gap of order $N^{p-1} \to 0$.

**Why per-target.** If step sizes were indexed by the *release* time instead, the $K$ increments of one target would carry different weights and Lemma 1 would fail (the corrections would no longer cancel). Indexing by the issue time restores it.

**Proof.** *Lemma 1′:* the same telescoping gives $\sum_{k=1}^r \Delta_{t,k} = \gamma_t(\alpha^* - M_t^{(r)})$. *Lemma 2′:* the proof of Lemma 2 goes through with each in-flight target contributing at most $\gamma_t \le \bar\gamma$ in absolute value, so $\alpha_s \in [-\bar\gamma(d_K+1), 1 + \bar\gamma(d_K+1)]$. *Weighted bound:* let $a_t := M_t^{(K)} - \alpha^*$ and $W_n := \sum_{t \le n} \gamma_t a_t$. Applying Lemma 1′ at horizon $n + d_K$ and bounding the pending sum (at most $d_K - d_1$ targets, each $\le \gamma_t \le \bar\gamma$) gives $|W_n| \le B$ for every $n$. *Abel summation:* since $a_t = (W_t - W_{t-1})/\gamma_t$,
$$\sum_{t=1}^N a_t = \frac{W_N}{\gamma_N} + \sum_{t=1}^{N-1} W_t\Big(\frac{1}{\gamma_t} - \frac{1}{\gamma_{t+1}}\Big).$$
Because $\gamma_t$ is non-increasing, $1/\gamma_{t+1} - 1/\gamma_t \ge 0$, so $|\sum a_t| \le B/\gamma_N + B(1/\gamma_N - 1/\gamma_1) \le 2B/\gamma_N$. Divide by $N$. $\square$

**Trade-off (synthetic, Phase 2b).** Decaying steps make the long-run bound vanish but slow adaptation late in the sample. Empirically, `decay_0.05` ($\gamma_0 = 0.05$, $t_0 = 50$, $p = 1/2$) behaves like a constant $\gamma \approx 0.02$.

### Corollary 1 (Group-Conditional RA-ACI)
Let each target be assigned a group $g_t \in \mathcal{G}$ at issue time using only information released before $t$, and maintain a separate state $\alpha^{(g)}$ updated only by events of targets in group $g$. Then for each group $g$ with $N_{S,g} \ge 1$ matured targets,
$$\left|\frac{1}{N_{S,g}}\sum_{t \in \mathcal{M}_{S,g}} M_t^{(K)} - \alpha^*\right| \le \frac{1}{\gamma N_{S,g}} + \frac{2d_K + 1}{N_{S,g}}.$$
**Proof.** Restrict Lemmas 1–2 to group $g$: targets of group $g$ issued after the last time $\alpha^{(g)} \le 1$ face $C_t = \emptyset$ and contribute $\le 0$; at most $d_K + 1$ in-flight group-$g$ targets contribute $\le \gamma$ each; at most $d_K - d_1$ group-$g$ targets are pending. The rest of Theorem 1's proof is unchanged. $\square$
*Empirical note:* with the volatility proxy used in Phase 2b, the group-conditional variant did **not** improve stress-period coverage; the guarantee is valid but the proxy is weak.

### Proposition 4 (The $d_K$ and $1/\gamma$ Terms Are Necessary)
Consider the *final-flip* adversary: for every bounded non-empty interval, all non-final vintages lie inside $C_t$ and the mature vintage lies outside; empty intervals are missed and whole-line intervals covered. For RA-ACI under this adversary, $N \cdot |\frac{1}{N}\sum_{t \le N} M_t^{(K)} - \alpha^*|$ returns to values of order $\alpha^*/\gamma + (1-\alpha^*)(d_K - d_1)$ infinitely often.

**Proof sketch.** Provisional releases always report coverage, so $\alpha$ rises by $\gamma\alpha^*$ per period until the corrections of the first missed targets arrive at lag $d_K$; during that window every issued target is missed. When the corrections arrive, $\alpha$ falls by $\gamma(1-\alpha^*)$ per period past zero, after which intervals are the whole line and covered. At the trough, Lemma 1 gives $\sum_{\mathcal{M}_S}(M_t^{(K)} - \alpha^*) = (\alpha_1 - \alpha_{S+1})/\gamma + \sum_{\mathcal{P}_S}(\alpha^* - M_t^{(k(t,S))})$, with $\alpha_{S+1} \approx -\gamma(1-\alpha^*)(d_K - d_1)$ and pending targets covered, which is of the stated order. The cycle repeats. **Numerical check:** for $(K, d_K) \in \{(2,4), (2,16), (3,8), (5,8)\}$ and $\gamma \in \{0.01, 0.05, 0.2\}$ over $N = 3000$, the maximum of $N \cdot \text{gap}$ over the second half of the sample is between 1.04 and 1.50 times $\alpha^*/\gamma + (1-\alpha^*)(d_K - d_1)$; the test asserts the weaker factor $\tfrac12$. A full proof with explicit constants is still to be written.

## 5. The Retroactive Wrapper Beyond ACI

The telescoping correction does not depend on what the state variable means. It only requires the state to be updated additively, by a step times (miss indicator − target rate). This section applies it to online quantile tracking of the interval radius, the P-part of conformal PID control (Angelopoulos, Candès & Tibshirani, 2023). That variant never issues the whole real line, and with two one-sided radii it can follow asymmetric (news-type) shifts.

### 5.1 RA quantile tracking (RA-QT)
Fix a step η > 0. **Symmetric:** issue $C_t = [\hat y_t - q_t,\ \hat y_t + q_t]$ (empty if $q_t < 0$). When vintage $k$ of target $t$ is first observed (say at time $s$), add to the radius
$$\Delta_{t,k} = \begin{cases}\eta\,(M_t^{(k)} - \alpha^*) & k \text{ is the first observed vintage of } t,\\ \eta\,(M_t^{(k)} - M_t^{(k')}) & \text{otherwise, } k' \text{ the previously observed vintage}.\end{cases}$$
**Asymmetric:** issue $[\hat y_t - q^L_t,\ \hat y_t + q^U_t]$ and run the same recursion separately for $M^{L}=\mathbb 1\{Y<\text{lower}\}$ and $M^{U}=\mathbb 1\{Y>\text{upper}\}$, each with target $\alpha^*/2$.

**Lemma 3 (telescoping).** For every target whose vintages are all observed, $\sum_k \Delta_{t,k} = \eta\,(M_t^{(K)} - \alpha^*)$; for every prefix of its observed vintages the partial sum is $\eta\,(M_t^{(k)} - \alpha^*)$. *Proof:* as Lemma 1. $\square$

**Lemma 4 (bounded radius).** Suppose $|Y_t^{(k)} - \hat y_t| \le B$ for all $t, k$, and $q_1 = 0$. Then for all $s$:
- symmetric: $-\eta(d_K+1) \le q_s \le B + \eta(d_K+1)$;
- asymmetric, each side: $-B - \eta(d_K+1) \le q_s \le B + \eta(d_K+1)$.

*Proof (upper bound).* If $q_t \ge B$ when target $t$ is issued, then every vintage of $t$ is covered, so all of its increments are $\le 0$: the first is $-\eta\alpha^*$ and the corrections are 0. Hence positive increments come only from targets issued while $q < B$. Fix $s$ with $q_s > B$, and let $\tau < s$ be the last issue time with $q_\tau \le B$. Targets issued in $(\tau, s)$ contribute only non-positive increments. Consider a target issued at or before $\tau$ with feedback still outstanding after $\tau$. By Lemma 3, what it contributes after $\tau$ is $\eta(M^{(k_{\rm end})} - M^{(k_\tau)}) \le \eta$, or $\eta(1-\alpha^*)$ if none of its vintages had arrived. Only targets issued in $[\tau - d_K, \tau]$ can have feedback outstanding after $\tau$, and there are at most $d_K + 1$ of them. So $q_s \le q_\tau + \eta(d_K+1) \le B + \eta(d_K+1)$.

*Lower bound, symmetric.* If $q_t < 0$, the interval is empty, every vintage misses, and all increments of $t$ are $\ge 0$. The same argument gives $q_s \ge -\eta(d_K+1)$.

*Lower bound, asymmetric.* A negative one-sided radius does not force a miss on that side. But if $q^L_t < -B$, the lower endpoint exceeds $\hat y_t + B \ge Y$, so every vintage misses below, and the argument applies at level $-B$. $\square$

### Theorem 3 (Final-vintage guarantee for RA-QT)
Under the conditions of Lemma 4, after all feedback for targets $1,\dots,N$ has arrived:
$$\Big|\frac1N\sum_{t=1}^N M_t^{(K)} - \alpha^*\Big| \;\le\; \frac{B}{\eta N} + \frac{d_K + 1}{N}.$$
For the asymmetric version this holds for each side with $\alpha^*/2$ in place of $\alpha^*$, so the two-sided miss rate is within twice the bound of $\alpha^*$.

*Proof.* By Lemma 3, once all feedback has arrived, $q_{\rm end} - q_1 = \eta\sum_t (M_t^{(K)} - \alpha^*)$. Lemma 4 gives $|q_{\rm end}| \le B + \eta(d_K+1)$, and $q_1 = 0$. Divide by $\eta N$. $\square$

**Remarks.**
1. **Comparison with Theorem 1.** The bound has the same form, with $B/\eta$ in place of $1/\gamma$. With the scale-aware choice $\eta = \text{lr}\cdot(\text{range of burn-in scores})$, $B/\eta \approx 1/\text{lr}$ whenever burn-in scores are representative. The step is fixed once, from information available at the end of burn-in, so it is predictable and the theorem applies conditionally on the burn-in. If $\eta$ instead varies by target, Lemma 3 gives the same bound for the $\eta$-weighted miss rate, $|\sum_t \eta_t (M_t^{(K)}-\alpha^*)| \le B + \max_t \eta_t\,(d_K+1)$. For a non-increasing sequence, an Abel-summation argument as in Theorem 2 gives an unweighted rate.
2. **Never the whole line.** Intervals always have finite width at most $2(B + \eta(d_K+1))$. This is the structural fix for ACI's whole-line intervals: ACI produces them when $\alpha_s \le 0$; quantile tracking has no such region.
3. **Same feedback penalty.** Prop. 3 carries over: delayed quantile tracking (mature labels only) receives feedback $d_K - d_1$ periods later than RA-QT, and its radius reacts correspondingly later after a shift.
4. **Verified in code.** `tests/test_rqt.py` checks Lemma 3 exactly, and checks Lemma 4 and Theorem 3 on bounded random and adversarial label streams for 4 release schedules × 2 step sizes × both versions.

### Proposition 5 (stale-miss overshoot: whole-line excursions scale with the feedback lag)
**Setting.** Consider ACI with a single feedback lag $d \ge 1$: $\alpha_{s+1} = \alpha_s + \gamma(\alpha^* - M_{s-d})$, with no update while $s - d < 1$. Delayed (mature-only) ACI is this recursion with $d = d_K$. By Lemma 1, RA-ACI is exactly this recursion with $d = d_1$ whenever no revision crosses the interval boundary ($M_t^{(k)} = M_t^{(1)}$ for all $k$).

**Persistent-shock scenario.** There is a time $\tau$ such that:
- **(C) calm before the shock:** targets $t \in [\tau - d, \tau)$ are covered, and $a := \alpha_\tau$ satisfies $0 < a$ and $a + d\gamma\alpha^* < 1$;
- **(S) shock:** every target issued in $[\tau, \tau + d + i^*)$ with a bounded non-empty interval ($0 < \alpha_t < 1$) misses. Here $i^* := \min\{i \ge 0 : a + d\gamma\alpha^* - i\gamma(1-\alpha^*) \le 0\}$.

Whole-line intervals ($\alpha_t \le 0$) are covered, by the endpoint convention.

**Claim.** Let $s_0 := \tau + d + i^*$ be the first issue time with $\alpha_{s_0} \le 0$, and let $W$ be the length of the first whole-line excursion, i.e. the number of consecutive issue times from $s_0$ with $\alpha \le 0$. Then:
1. **Overshoot:** $-\gamma(d+1) \;\le\; \min_s \alpha_s \;\le\; -\gamma(1-\alpha^*)\,d$;
2. **Excursion length:** $\dfrac{d}{\alpha^*} \;\le\; W \;\le\; d + 2 + \dfrac{d+1}{\alpha^*}$, **whatever** the step size $\gamma$;
3. **Revision-aware feedback:** under the no-crossing condition, RA-ACI's excursion satisfies the same bounds with $d_1$ in place of $d$. The ratio of excursion lengths, delayed to RA, is therefore at least $\dfrac{d_K/\alpha^*}{d_1 + 2 + (d_1+1)/\alpha^*}$, which is about $d_K/(d_1+1)$ for small $\alpha^*$.

**Proof.**
- *Rise phase.* For $s \in [\tau, \tau+d)$, feedback comes from targets in $[\tau-d, \tau)$, which are covered by (C). So $\alpha_{\tau+j} = a + j\gamma\alpha^* \in (0, 1)$ for $j = 0, \dots, d$.
- *Descent before the crossing.* For $i \ge 0$, the feedback at time $\tau + d + i$ is from target $\tau + i$. Every target issued in $[\tau, s_0)$ has $\alpha \in (0,1)$, either by the rise phase or because $\alpha$ is still positive and decreasing, so by (S) it misses. Hence $\alpha_{\tau+d+i} = a + d\gamma\alpha^* - i\gamma(1-\alpha^*)$ for $0 \le i \le i^*$, and $b := \alpha_{s_0} \in (-\gamma(1-\alpha^*), 0]$.
- *Stale misses.* For $j = 1, \dots, d$, the feedback at time $s_0 + j - 1$ is from target $s_0 - d + j - 1 \in [\tau + i^*, s_0)$, which missed. So $\alpha$ keeps falling for $d$ more periods: $\alpha_{s_0 + d} = b - d\gamma(1-\alpha^*) \le -\gamma(1-\alpha^*)d$. This gives the upper bound in item 1.
- *The lower bound in item 1* is Lemma 2 with $K = 1$.
- *Recovery.* From $s_0 + d$ on, the feedback is from targets issued at or after $s_0$. These are whole-line, hence covered, for as long as $\alpha \le 0$ at their issue time. Feedback arrives $d$ periods after issue, and $\alpha$ is non-positive on $[s_0, s_0+d]$ and rises thereafter. So every feedback received while $\alpha \le 0$ comes from a covered target, and $\alpha_{s_0+d+j} = \alpha_{s_0+d} + j\gamma\alpha^*$ until it first exceeds 0.
  - **Lower bound on $W$:** this needs $j > (1-\alpha^*)d/\alpha^*$, so $W \ge (d+1) + \lfloor (1-\alpha^*)d/\alpha^* \rfloor \ge d/\alpha^*$.
  - **Upper bound on $W$:** by item 1, $\alpha_{s_0+d} \ge -\gamma(d+1)$, so at most $\lceil (d+1)/\alpha^* \rceil$ rising steps are needed, and $W \le d + 1 + (d+1)/\alpha^* + 1$.
- *Item 3.* Under no crossing, RA-ACI's increments for target $t$ are $\gamma(\alpha^* - M_t^{(1)})$ at $t + d_1$ and 0 afterwards (Lemma 1). Its state follows the lag-$d_1$ recursion, and items 1–2 apply with $d = d_1$. $\square$

**Reading.**
- The collapse of delayed ACI into whole-line intervals after a shock is *structural*. Its length is at least $d_K/\alpha^*$ periods, and no step size shortens it: a smaller $\gamma$ delays the crossing (more missed intervals before it) but does not shorten the excursion.
- Example: quarterly data with a 4-quarter maturity and $\alpha^* = 0.1$ give at least 40 consecutive uninformative intervals. With first-release feedback ($d_1 = 1$), RA-ACI's excursion is at most $1 + 2 + 20 = 23$.
- This matches the OECD/US evidence, where delayed ACI spent 23.5–36.6% of periods at the whole line against 4.8–7.5% for RA-ACI, and the recovery advantage was confirmed there (H2, v1).
- It also predicts the surveillance results. Delayed *quantile tracking* has no whole-line region (Theorem 3, Remark 2), so the mechanism is absent, and RA showed no recovery advantage over delayed QT (v2, v3).
- **Scope.** The scenario assumes that every bounded interval misses during the shock, and (for item 3) that revisions do not cross the boundary. It is a worst-case mechanism, not a distributional statement.

**Verified in code.** `tests/test_prop5.py` checks items 1–2 exactly over 180 configurations: $d \in \{1,2,4,8,12\}$, $\gamma \in \{0.005, 0.02, 0.05, 0.2\}$, $\alpha^* \in \{0.05, 0.1, 0.2\}$, and three initial levels.
