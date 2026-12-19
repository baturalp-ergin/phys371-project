# Kinetic Monte Carlo (BKL algorithm): general method

General reference for every Monte Carlo code in this project. It describes the method
itself; model-specific details (which events exist, their rates) are in the model files.

References:
- [BKL] A. B. Bortz, M. H. Kalos, J. L. Lebowitz, J. Comput. Phys. 17, 10 (1975):
  the rejection-free "n-fold way", introduced for Ising spin systems.
- [G] D. T. Gillespie, J. Comput. Phys. 22, 403 (1976): the same idea ("direct method")
  for chemical kinetics.
- [YY] A. F. Yeşil, M. C. Yalabık, Phys. Rev. E 93, 012123 (2016), Sec. II: the version
  used in our article, including time-dependent boundary rates.
- [MN] M. Matsumoto, T. Nishimura, ACM Trans. Model. Comput. Simul. 8, 3 (1998):
  Mersenne Twister.
- [FP] H. Flyvbjerg, H. G. Petersen, J. Chem. Phys. 91, 461 (1989): block averaging.
- [LS] P. A. W. Lewis, G. S. Shedler, Naval Res. Logist. Q. 26, 403 (1979): thinning.

---

## 1. What is simulated

A continuous-time Markov process on configurations C, with transition rates w(C → C′)
that depend only on the current configuration (and, if driven, on the time t).
Its probabilities obey the master equation

    dP(C,t)/dt = Σ_{C′} [ w(C′→C) P(C′,t) − w(C→C′) P(C,t) ].

Kinetic Monte Carlo (KMC) does not solve this equation for P. It generates individual
trajectories C(t) that are exact samples of the process. Averages over trajectories, or over
time in a steady state, converge to the master-equation averages, with a statistical error
that decreases as 1/√(number of independent samples).

---

## 2. Why the algorithm is exact

Let configuration C allow events e = 1, …, M with rates r_e > 0, and let R = Σ_e r_e.
The rates do not depend on how long the system has already spent in C (Markov property).
Then each event can be viewed as an independent exponential clock with rate r_e, and the
system performs whichever event rings first. Two standard properties of exponential
variables follow:

1. **When:** the first ring time is exponential with rate R, P(Δt > s) = e^{−Rs}.
   Sampled by inverse transform as Δt = −ln(u)/R, with u uniform in (0, 1].
2. **Which:** event e rings first with probability r_e/R, independently of Δt.

So drawing "when" and "which" separately reproduces the process exactly [BKL, G]. No time
step is introduced and nothing is approximated; the only error is statistical.

Using the mean waiting time 1/R instead of a random Δt keeps the visited sequence of
configurations correct but distorts time-dependent quantities (time correlations,
response to a time-dependent drive). It must not be used here.

---

## 3. The algorithm

```
initialize: configuration C, time t = 0, list of allowed events with rates, R
repeat:
    u1 uniform in (0,1]   ->  dt = -ln(u1) / R
    accumulate measurements over [t, t + dt) with the CURRENT configuration
    t = t + dt
    u2 uniform in [0,1)   ->  choose e with  sum_{k<e} r_k <= u2*R < sum_{k<=e} r_k
    apply event e
    update only the events whose rates changed, and R
```

Every step changes the configuration: the method is rejection-free.

---

## 4. Efficient event selection

The cost per step is dominated by choosing e and updating the event list.
- **Classes of equal rate (used here).** Group events with the same rate. Keep each class
  as an array plus a position index, so that adding or removing an event is O(1)
  (remove by swapping with the last element). Choose a class with probability
  (class size × class rate)/R, then a uniformly random member. O(1) per step.
- **Many different rates.** Linear search of the cumulative sum is O(M); a binary tree of
  partial sums is O(log M). Not needed when only a few distinct rates occur.
- **Local updates.** An event changes only a few sites, so only events involving those
  sites can change. Recompute exactly those, never the whole list.

Example of the fundamentals in a TASEP: the events are particle entry (rate α, if the first
site is empty), hopping to an empty neighbouring site (rate 1), and exit (rate β, if the
last site is occupied). All hops share rate 1 and form one class; entry and exit are single
events. After a hop between sites i and i+1, only the hops involving sites i−1 … i+2 and the
boundary events can change.

---

## 5. Time-dependent rates

### 5.1 Piecewise-constant rates (square-wave drive)
Rates change only at known switch times t_s. Exact procedure, as in [YY] Sec. II:
1. Draw Δt with the current total rate R.
2. If t + Δt > t_s: accumulate measurements up to t_s, set t = t_s, apply **no** event,
   switch the rates, recompute R, and draw a new Δt.
3. Otherwise proceed normally.

This is exact because of the memoryless property: the waiting time left after t_s does not
depend on the time already waited.

### 5.2 Smoothly varying rates (e.g. sine drive)
Use thinning [LS]. For each time-dependent event, choose a bound r_e^max ≥ r_e(t) for all t.
Run the algorithm with the bounds in R. When such an event is selected at time t, carry it
out with probability r_e(t)/r_e^max; otherwise nothing happens (time still advances). This
is exact for any bounded r_e(t). The efficiency drops if the bound is much larger than the
typical rate.

---

## 6. Measurements

- **Time-weighted averages.** A configuration that lasts Δt contributes A(C)·Δt; divide by
  the total measuring time. Averaging over steps (unweighted) is wrong, because short-lived
  and long-lived configurations would count equally.
- **Lazy accumulation.** For site-resolved averages, store the time of each site's last
  change and add (t_now − t_last)·value only when the site changes; flush at the end.
  This gives the same result as adding every step, at much lower cost.
- **Currents.** Count events of a given type (e.g. exits) and divide by elapsed time.
- **Histograms.** Add Δt to the bin of the current value (e.g. particle number).
- **Phase-resolved averages (periodic drive).** Divide the period into bins and add each Δt
  to the bin(s) it overlaps, splitting intervals that cross a bin boundary.
- **Steady state.** For a finite system whose dynamics connects all configurations, the
  stationary distribution is unique and time averages converge to it. Discard an initial
  transient (warm-up) and check that doubling it does not change the results.
- **Monte Carlo step (MCS).** Conventions differ between papers (e.g. [YY]: 1 MCS = N × N
  events). Always state the definition, and report both the number of events and the
  elapsed time t.

---

## 7. Statistical errors

- **Independent runs** with different seeds: error of the mean = standard deviation over
  runs / √(number of runs).
- **Block averaging** [FP] within one run: split the measuring time into B equal blocks and
  take std(block means)/√B. Repeat with longer blocks until the estimate stops growing; the
  plateau is the correct error. Consecutive configurations are correlated, so the naive
  error (all data treated as independent) is too small.
- **Autocorrelation time.** For a time average over a duration T,
  Var(mean) ≈ 2 τ_int Var(A)/T, with τ_int = ∫_0^∞ C(s)/C(0) ds. The effective number of
  independent samples is about T/(2 τ_int).
- **Periodic drive.** Whole periods are the natural blocks.

---

## 8. Random numbers

- Use the reference implementation of the Mersenne Twister, MT19937 [MN] (period 2^19937 − 1).
  Before first use, check the integer output against the published reference output file.
- Uniform doubles in [0,1) with 53-bit resolution: `genrand_res53()`. For the waiting time
  use u = 1 − genrand_res53(), which lies in (0,1], so ln(0) cannot occur.
- To choose one of n items, use (int)(u·n) with u in [0,1) (no modulo bias), and guard
  against the value n.
- Give every run its own seed and record it in the output.

---

## 9. Rejection-based alternative (for comparison only)

A simpler but less efficient exact scheme (uniformization): let candidate events occur at a
constant total rate K·r_max (K candidates, each with the maximum rate r_max). Draw Δt from
an exponential with that rate, pick a candidate uniformly, and carry it out with probability
r_e/r_max (r_e = 0 if the move is blocked). This is also exact, but most attempts are
rejected when many moves are blocked or slow, which BKL avoids. It is useful only as a
cross-check and for the efficiency comparison.

---

## 10. Checklist of common errors

- Unweighted (per-step) averages instead of time-weighted ones.
- Forgetting to update R or a neighbouring event after a move.
- ln(0) from u = 0; modulo bias; reusing seeds.
- 32-bit counters overflowing (use 64-bit integers for event counts).
- Loss of precision in t over ~10^9 events: keep t in double precision; for a periodic drive
  keep an integer period counter plus the time within the current period.
- Reporting numbers without error bars.
