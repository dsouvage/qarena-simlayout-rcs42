# A matching lower bound on JUPITER kernel time

On the pinned `sl-rcs42-J` instance, every valid schedule with communication time 3259791969/390625000 has kernel time at least **2403911453191/1046875000000**. The included schedule attains both bounds. This is a lexicographic optimum. The communication and kernel prices in the separate total-time objective may be traded against one another.

The [replay](verify.py) starts with the official check of the artifact and then proves the lower bounds below. Integer masks represent sets, with bit i denoting interaction i or wire i as appropriate. Proof files with extension `.zlib` are zlib-compressed JSON. Their integers suggest inequalities to try. The replay checks the inequalities and repeats the exclusions itself. No optimization solver or external services enter the replay.

## Reducing the circuit

Keep the 355 two-target fSim gates of the 1,237-gate circuit. The verifier assigns each fSim general commutation type on both wires. Contacts on each wire must therefore retain their original order. Use the directed acyclic graph with edges between consecutive retained contacts on each wire. Removing all single-wire gates and deleting any empty kernels can only lower cost. For the reverse construction, attach each single-wire gate to the next fSim on that wire, or to the preceding fSim at the end of that wire. Sort the resulting gates within each kernel by original index. This respects every wire order and leaves the kernel's wire set unchanged. The checker reconstructs the artifact this way.

The [communication argument](simlayout/syndrome/jupiter/proof.md) establishes the primary minimum independent of kernel cost. In brief, an increasing chain of contacts linked by common wires cannot be marked successively on a wire blocked throughout each successive stage. A contact may carry multiple marks. Otherwise the first mark must be postponed beyond the first stage, the second beyond the second stage, and so on. The [chain and fee checks](simlayout/syndrome/jupiter/proof.py) imply the minimum requires exactly three network exchanges with no other exchanges. Both outer exchanges move all nine nonlocal positions. The unique cheapest middle choice moves both device positions and five network positions. The stationary pair is either {0,1} or {35,36}. Reflecting the six rows of the circuit exchanges those alternatives. [check_bounds.py](check_bounds.py) checks that reflection preserves the entire fSim precedence graph and the restrictions below. We use the second orientation.

### Admissible routes

Write A, B, C, D for the nonlocal wire sets of the four stages. A and B are disjoint, C and D are disjoint, and B and C intersect in the stationary pair. The chain test for A, the stationary pair and D restricts A to a set of 14 wires and D to 12. [route_probe.py](route_probe.py) computes these sets.

For A take the largest executable prefix greedily. For D take the largest suffix in reverse. The two are disjoint in every case here. Moving either set of contacts to its respective stage preserves feasibility whenever a schedule exists. Among the remaining contacts a chain starting on B and ending on C is impossible, as the first contact must wait until stage two and the last must finish by stage one, numbering stages from zero. Conversely, postpone every contact touching B and all its descendants. The postponed part avoids C whenever there is no such chain. This yields an exact compatibility test for the two interior sets.

[domains.py](domains.py) groups equal outer prefixes and suffixes, removes potential B or C wires lacking seven compatible partners and tries all remaining disjoint seven-wire choices on each side of the stationary pair. Every route has a slot assignment. Reserve the stationary pair for network positions, choose two of each set's other wires as device positions, and pair changed slots. The cost depends only on the number of network changes and the device positions changed.

A forward greedy pass computes the earliest possible stage of each interaction. A backward pass computes the latest. Its eligibility mask includes stages in that interval where both wires are available. Any schedule respects these masks. A precedence-respecting assignment inside the masks can be executed in stage order. Replacing all four masks by supersets can only add options.

[verified_domains.py](verified_domains.py) checks 937,268,640 ordered sequences of nonlocal sets for this orientation, compressed to 220,590 distinct eligibility tuples. It checks that all are covered by 28,920 maximal tuples. These counts disregard slot permutations.

## What a kernel can contain

A group of interactions in a single kernel is order-convex. Every interaction on a dependency path between two of its members must also be in the kernel. A connected convex group can be constructed from its earliest member by repeatedly adjoining a neighbor and closing under such paths. When constructing a particular connected convex group, neither operation needs to leave it. [kernel_model.py](kernel_model.py) enumerates all 102,641 such groups with at most seven wires. Distinct connected components within one kernel have disjoint wires and are incomparable. A shared wire implies comparability, and a connecting path must lie in the group by convexity.

Let K(w) denote the official price of a kernel with w target wires. All gates in this circuit are target-only, and K strictly increases with w. Since 3 K(5) < K(7), a width-seven kernel can be replaced whenever its contacts split into at most three valid width-at-most-five groups. A disconnected width-seven kernel has at most three components, each of width at most five. For every one of the 73,952 connected cases, [check_bounds.py](check_bounds.py) first tries circuit-order chunks. For the remaining groups it tries all subsets of five wires, taking the largest legal prefix that fits and recursing on the remainder. Removing contacts outside the subset and their descendants gives such a prefix. Every replacement stays in its original stage. There are at most 355 nonempty resulting kernels and three exchanges, within the operation limit.

Consequently we need only 28,689 connected components of width two through six, together with all possible legal combinations of them into disconnected kernels. The latter combinations are included in the final search.

## Integer price inequalities

For a stage assign integer prices y(i) to its interactions. Two connected components conflict if they overlap, or if some contact in each precedes a contact in the other. They cannot both be used, even as parts of disconnected kernels. [clique_bound.py](clique_bound.py) computes the conflict graph. A clique is a set of pairwise conflicting components, so at most one of them is used. For each stated clique the checker verifies the pairwise conflicts. Deduct its positive toll from the value of every member. For a component j the resulting adjusted price v(j) is its sum of interaction prices less these tolls. For the active set T let

    P = sum of y(i) over T minus the sum of the tolls.

Any cover has sum of adjusted prices at least P. Initially take h(w) to be the maximum of zero and all adjusted prices of connected components of width w. In increasing width order, raise h(w) to at least h(p) + h(w−p) for every split into widths at least two. This also bounds disconnected kernels. A feasible histogram with n(w) kernels of each width satisfies

    sum n(w) h(w) >= P.

For coarser tests set S = max h(2), …, h(5) and W = h(6). Write a for the number of kernels of width two through five and b for the number of sixes. Then a S + b W >= P. Increasing S or W remains sound.

### Exact stage exclusions

At a fixed histogram the slack is the left side of the histogram inequality less P. A negative slack excludes that histogram immediately. Each kernel debits h(w) minus its sum of component values. Debits are nonnegative and their total cannot exceed the slack. [stage_proof.py](stage_proof.py) enumerates width partitions and all choices of disjoint, incomparable components with those widths, eliminating candidates that already exceed a slack. At fixed (a,b), [local_prices.py](local_prices.py) also allows any small width and charges S in place of its cap.

In either version, a recursive exact cover chooses an uncovered interaction and branches over every still compatible kernel that contains it. If the number of candidates of a given width equals its remaining multiplicity, they are forced. The search checks available widths, conflicts and cumulative slack constraints. Tracking only some of the latter is a relaxation. A complete cover must admit a topological ordering of kernels. Search limits can cause a retry with separate histograms or a failed replay. A truncated search cannot justify an exclusion.

## Coarse kernel cost

Let D0 = 2093750000000, C = D0 K(2) = 71951171025 and delta = D0 (2 K(2) − K(6)) = 6452902676. The integer

    R(a,b) = (a + 2b) C − b delta

is at most D0 times the actual kernel price. Set L = R(63,2) = 4807822653323. The following sections prove R >= L on every route. Direct finite enumeration in [verify.py](verify.py) shows the only pair with R between L and D0 × (63 K(5) + 2 K(6)) is (63,2). That upper cost covers the witness. Thirty-six six-wire kernels alone exceed it.

### Outer stages

For each eligibility tuple, a possible first-stage interaction set is an ideal of the precedence graph between the interactions forced into stage zero and those eligible there. An ideal contains the ancestors of each member. For the last stage use the reversed graph. [boundaries.py](boundaries.py) lists all 539 first-stage and 405 last-stage possibilities. For each endpoint E, [outer_prices.py](outer_prices.py) computes lower bounds a_E(b) from its integer prices for b from zero through 20. At the current cheapest pair for that endpoint, the replay repeats 138 first-stage and 156 last-stage exact exclusions from the two endpoint record files. Each exhaustive failure increases the lower count by one at that b.

For early screening replace E by its cheapest pair (a*,b*) under these lower counts. Any omitted b of at least 21 costs more, checked explicitly. This replacement only lowers the scalar R. It does not assert that different endpoint counts satisfy a price inequality for the replaced pair.

## All middle prefixes

Let H be the interactions before the middle exchange. For eligibility tuple v, H is an ideal in the interval

    [complement of (v2 union v3), v0 union v1].

The checker finds 258 distinct intervals. [milestones.py](milestones.py) decomposes their union into 126 disjoint intervals. [exact_support.py](exact_support.py) checks that the bounds are ideals, each piece lies inside an original interval, and distinct pieces do not intersect. In each original interval it checks that its ideal count equals the sum of all its intersections with the pieces. To count ideals, branch on including an interaction and all its ancestors, or excluding it and all its descendants. There are **13,883,754** distinct H.

In a piece [A,B], the comparability components of B minus A can vary independently. [wide_support.py](wide_support.py) partitions them into two collections and tests the full product of their ideal sets. For one half let U be H on the first half and its complement on the second. The outer assignment E must lie in U and in the corresponding outer eligibility set. U minus E must fit the interior eligibility set. The implementation retains all original intervals containing H and caches these tests by that set and the variable part of U that can occur in the outer stage. All other interactions eligible for this endpoint always belong to this half. The two endpoints are initially allowed to use different routes, a relaxation.

### Half-cost bounds

For the interior stage, the price sum over U minus E equals the sum over U less the sum over E. To price the whole half after endpoint replacement, add the least of

    a* S + b* W − sum of y(i) on E

over the allowed E, and subtract the clique tolls. This is valid for the artificial counts of the replaced endpoint plus the actual interior counts. Recovering a lower scalar cost for these counts also bounds the original half. Extra choices in the artificial price table can only weaken this step.

A further improvement comes from each connected component's nonnegative slack h(w) − v(j). Their total can be added to P, since the sum of component caps is at most the kernel cap. Select the variable interactions of the current interval that are never eligible for the relevant endpoint. Split these into disjoint regions by comparability. For each component divide its slack by the number of regions it touches, rounding down, and allocate this amount to each touched region. Components touching none contribute nothing. Components outside the maximum half cannot occur. A clique with no usable member need not be charged.

Each region sees the ordered list of nonempty intersections with components in a real schedule. Components of one kernel are incomparable and can be processed separately. For each possible intersection Q use the smallest allocated amount among components having that intersection. For an ideal X of the region, start at F(empty) = 0 and evaluate

    F(X) = min over Q of F(X minus Q) + allocated minimum for Q,

requiring X minus Q to be an ideal. The second half uses reversed precedence. Every actual sequence is represented, so the sum of regional minima bounds the total slack from below.

For each of 1,230 price vectors per side, normalize by D/S with D = 1000000, rounding lower terms down and the six-wire coefficient up. Raise S first if needed so that the rounded, grouped coefficient B is at most 1.9 D. Each resulting constraint has the form a D + b B >= p. For u = a + 2b the maximum allowed b is at most

    min of floor(u/2) and floor((u D − p)/(2 D − B)) over the constraints.

Use the smallest nonnegative u with u D at least every p. Raising u by one increases that upper bound on b by at most ten. Since C > 10 delta, the smallest u and its largest allowed b give a lower bound on R. Add the two half bounds. All passes retain equality at L.

### Separating the endpoints

For every surviving H, [exact_support.py](exact_support.py) next tests individual compatible endpoints. It adds each endpoint's independent scalar minimum to a normalized price bound on precisely U minus E. With less rounding freedom, the later tests explicitly compute the required small count at each interior six-wire count from zero through 35. These tests use the original price families plus 300 additional price vectors per side. They take the maximum with the earlier half bounds. An endpoint can be removed if its half bound plus the least bound on the opposite side exceeds L. Later cuts only raise these bounds.

The `Pairing` tests require that the four stage masks fit one common route. The checker obtains minimum surviving lower bound L. Thus every candidate with actual cost no greater than the witness must have a total of exactly 63 small kernels and two sixes. To enumerate the remaining choices, distribute the two sixes between the stages, retain the endpoint and interior lower counts and enforce each half bound. It suffices to take the minimum allowed number of small kernels for each half, trying every split attaining that number. Any additional small kernel increases R by C beyond L, since the two half bounds already sum to at least L.

## Resolving the final tie

There are 301 distinct remaining combinations across 69 middle prefixes. A stage case is determined by its interaction set, small count and six-wire count. The checker reuses a stage result across combinations. It first allows any small width and then tries individual histograms in increasing exact price order, stopping once no cheaper histogram remains. It verifies any selected partition and its topological order. The least prices on the four stages add because their fixed assignments respect the original boundaries.

The replay checks 173 stage cases with 552 histogram tests including the initial grouped tests. It visits 416,947 search nodes in that last step. It excludes 201 combinations and evaluates 100 feasible ones. The minimum of these costs is **2403911453191/1046875000000**, matching [jupiter-optimum.json](jupiter-optimum.json). The two objectives in the exchange record are therefore settled for this pinned circuit and model.
