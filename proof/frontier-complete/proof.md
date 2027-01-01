# Least Frontier kernel price after minimizing communication

All prices below use the official QArena Frontier model for the supplied `sl-rcs42-F` instance. The [replay](verify.py) checks that the 67-kernel candidate is accepted with communication 3289893879/390625000 and kernel price 4578131763293/1496875000000. It then rules out cheaper communication and every cheaper kernel partition at the same communication.

The main finite tests are in [frontier_support.py](frontier_support.py). A bit mask denotes a set of interactions or wires. The compressed files contain proposed integer prices and clique tolls. The checker recomputes all price bounds and search exclusions. It uses no solver output as an optimality assumption.

## Ordering and routes

The circuit consists of 355 two-target fSim interactions and single-wire gates. The verifier gives an fSim general commutation type on each target. Consecutive interactions on each wire must execute in order, giving the directed acyclic graph in [kernel_model.py](kernel_model.py). Removing the single-wire gates and deleting empty kernels only weakens the lower-bound problem. Conversely each single-wire gate can be attached to the next fSim on its wire, or the last fSim when there is no next one. Sorting each kernel by circuit index respects every wire order without adding a target wire. This construction reproduces the included candidate.

The [earlier communication argument](simlayout/syndrome/jupiter/proof.md) applies to both machines. An increasing chain of interactions sharing successive wires cannot be marked on one permanently nonlocal wire per stage. Otherwise the first mark would have to run after the first stage, the next after the next stage and so on. Marks may coincide. The [communication checker](simlayout/syndrome/jupiter/proof.py) exhaustively tests the required short marked chains and compares fees. At the minimum there are three network exchanges and no other exchanges. The outer ones move all ten nonlocal positions. The unique cheapest middle choice moves five network positions and all three device positions.

The two stationary wires are {0,1} or {35,36}. [check_bounds.py](check_bounds.py) verifies that reflection of the six grid rows preserves the full fSim dependency graph and exchanges the two alternatives. Single-wire gates can always be restored. It therefore suffices to consider {35,36}.

For the four stages let A, B, C, D be their ten nonlocal wires, numbering the stages from zero. A and B are disjoint, C and D are disjoint, and B and C meet in the stationary pair. The chain test on A, the pair, and D restricts A to a zone of 14 wires and D to 12. The checker uses the necessary test with at least nine outer wires, which applies in particular to ten.

With A fixed, greedily take every executable interaction into a prefix. With D fixed, greedily take a suffix in reverse. They are disjoint in every tested case. Both choices can be made simultaneously in a feasible assignment because the first set contains all its predecessors and the second all its successors. The remainder fits B and C exactly when no chain in it starts by touching B and ends by touching C. Necessity follows by considering where those contacts could run. Conversely postpone all contacts touching B and their descendants. This leaves a first part avoiding B and a postponed part avoiding C.

[route_probe.py](route_probe.py) implements this chain compatibility test. The checker removes wires that lack eight possible partners and tries all remaining disjoint eight-wire choices on the two sides of the stationary pair. Every surviving nonlocal-set sequence admits hardware slots. Reserve the stationary pair for network slots, choose three other wires for device slots and pair the changed slots. Only the set of changed device positions and the number of changed network positions affect the bill.

Greedy forward prefixes and backward suffixes give the earliest and latest possible stages of each contact. Between these limits, a stage is eligible when both wires are local. A schedule must respect these four eligibility masks. Conversely a precedence-respecting assignment within them can be executed in stage order. A tuple of supersets can only increase the choices.

The checker counts 6,567,858 sequences of nonlocal sets in the retained orientation and 5,130 distinct eligibility tuples. It checks that the [dominance reduction](domains.py) covers them all with 2,084 maximal tuples and checks every representative by recomputing the direct stage windows.

## Pricing the kernels

The width cap is six. A kernel is order-convex, so every interaction on a dependency path between two of its members also lies in the kernel. Every connected convex group can be grown from its earliest member by adding a neighboring contact and closing under intermediate dependencies. Neither operation has to leave a prescribed group. [kernel_model.py](kernel_model.py) enumerates all 28,689 connected groups of width two through six. Distinct connected components of one kernel are incomparable and wire-disjoint. Otherwise a path inside the kernel would connect them, since contacts sharing a wire are comparable.

Give each interaction i an integer price y(i). Two connected groups conflict if they overlap or have dependencies in both directions. They cannot both be selected, even as pieces of a disconnected kernel. [clique_bound.py](clique_bound.py) computes those conflicts. Check that each given clique is pairwise conflicting, and deduct its positive toll from the price of every member. Since a cover can use at most one member, its sum of adjusted component prices is at least

    P = sum of interaction prices on the stage minus the sum of the tolls.

Initialize h(w) to the maximum of zero and the adjusted component prices at width w. In increasing width order raise h(w) to at least h(p) + h(w−p) for every valid split of w into widths of at least two. This also bounds the price of disconnected kernels. For every feasible histogram n,

    sum n(w) h(w) >= P.

At a fixed histogram, the difference between the two sides is its slack. A candidate kernel debits h(w) minus the sum of the adjusted prices of its connected components. These debits are nonnegative and in total cannot exceed the slack. [stage_proof.py](stage_proof.py) enumerates all width partitions and choices of disjoint, incomparable components respecting the slack. It then solves exact cover by branching over every still available choice at a required contact or using a forced column. It enforces multiplicities, conflicts and selected cumulative debit bounds. Omitting other debit bounds only relaxes the search. Complete covers must have an acyclic order of kernels.

The checker enumerates histograms in increasing exact price order. All cheaper feasible histograms excluded before the first solution give a lower bound. When a search limit is reached, the current histogram's price is used as a lower bound and that histogram remains possible. Only a completed empty search can exclude it.

## Counting assignments

For an eligibility tuple v, the first-stage mask is an ideal between the contacts forced there and those eligible there. An ideal contains all predecessors of every member. The last-stage mask is an ideal for reversed precedence. [boundaries.py](boundaries.py) enumerates 407 and 225 possibilities, respectively. The stage-specific price files bound each endpoint's kernel bill by testing possible counts of widths two through four, five and six. The lower price for the first bucket uses the cost at width two.

Let H be the prefix of fSim interactions completed before the middle exchange. It is an ideal between the complement of (v2 union v3) and (v0 union v1). [milestones.py](milestones.py) decomposes the union of 48 intervals into 48 disjoint pieces. The checker verifies that the bounds are ideals and that the pieces are disjoint and lie inside the original union. It checks the ideal count of every original interval against the sum of the counts of its intersections with the pieces. To count ideals, branch on including a contact and all its ancestors or excluding it and all its descendants.

There are 368,873 distinct H. Within each interval the comparability components of the variable contacts can vary independently. [wide_support.py](wide_support.py) generates the full product of the ideals of two collections of these components. For one half let U be H, or its complement for the second half. A possible endpoint E is contained in U and in the outer eligibility mask. U minus E must fit the corresponding inner eligibility mask. The masks for the first and last stages do not overlap. All contacts eligible for the endpoint are therefore fixed in this half except those also eligible for the opposite interior stage. Caching uses that variable portion together with all original intervals containing H.

## Efficient exact lower bounds for the interior

Multiply the official costs K(w) by 5987500000000 to obtain integer prices c(w). For a single stage let u count one unit for each kernel of width up to five and two per six. Let m count widths two through four, and b count sixes. A lower cost in these units of time is

    u c(5) − m delta − b epsilon,

where delta = c(5) − c(2) and epsilon = 2 c(5) − c(6). Both are positive.

For each of the 660 interior price records per side, set S to the maximum of h(2) through h(5) and the ceiling of h(6)/2. With D = 1000000, normalize by D/S. Round interaction prices down and tolls up. Round the coefficients for the narrow and wide discounts down, obtaining

    u D − alpha m − beta b >= p.

Here alpha is a lower approximation to D times one minus max(h(2),h(3),h(4))/S. Beta is a lower approximation to D times two minus h(6)/S. Each is nonnegative. The right side p sums the normalized prices of exactly the interior contacts and subtracts the normalized tolls. All vector operations use bounded integer arrays.

Take the least nonnegative u with u D at least all p. For the first screening pass, group alpha downward to multiples of 10000 and ignore positive values below 70000. Bound m by the minimum of u and floor((u D − p)/alpha) for positive retained coefficients. Bound b by floor(u/2). Raising u by one raises these two upper bounds by at most 15 and one respectively. The checker verifies c(5) exceeds 15 delta + epsilon. Thus evaluating this relaxed lower price at the least u also bounds every larger u.

For the second pass, at the least u use all positive alpha values to cap m. Then cap b by floor((u − m)/2) and by floor((u D − p − alpha m)/beta) for all positive beta. Losing one narrow kernel would cost more than the possible benefit of all additional sixes at this fixed u. The checker verifies u below 100 and delta above 50 epsilon. For larger u use the monotone relaxed bound at u + 1. Taking the smaller of the two bounds preserves every possibility.

A half consists of its endpoint and the complementary interior mask. Add their lower prices and compare with the least cost on the other side. If the sum reaches the witness, the half cannot participate in a strict improvement. Testing the halves independently initially relaxes the common-route condition. Subsequent filtering requires a shared route.

## Final cases

The first screen leaves 1,143 middle prefixes and the more precise price test leaves 1,102. Recheck the relevant 142 first-stage and 47 last-stage assignments by the ordered histogram search. Six prefixes and eleven complete assignments remain. On those assignments, each stage is charged independently. A better lower bound for a particular stage mask applies every time that same mask occurs.

The file `stage-order.json` specifies the order in which to revisit stage masks. The checker recomputes the upper cost that could still matter for each search and repeats the exclusions. Thirteen stage checks, eight individual histogram searches and 96,749 final search nodes eliminate all eleven assignments. No cheaper schedule at the minimum communication price remains.

The matching witness has six width-four and 61 width-five kernels. Thus the least kernel charge at the minimum communication price is exactly 4578131763293/1496875000000 model seconds.
