# Global optimality for the total-time objective

The [exchange argument](proof.md) fixes communication at its minimum. A lower total time could in principle come from paying more to exchange wires and less for kernels. The argument below rules out every strict improvement of this kind.

## General lower bounds and exchange patterns

Use the same interaction order, convex groups and integer component prices as in the exchange argument. Width-seven groups may be replaced even if doing so exceeds the operation cap, since the replacement is only used to prove a lower bound in a relaxed problem. Empty stages and single-wire-only kernels may be ignored. Write a for the number of width-two through width-five kernels, b for the number of sixes and u = a + 2b.

Without restricting the stage assignments, the connected-component inequalities in `all-cliques.json` certify kernel time at least 573996142531/261718750000. For each b up to 35 the checker takes the integer ceiling of every required small count and charges a K(2) + b K(6). Thirty-six sixes would already exceed the available kernel budget. Subtract this lower bound from the witness total to obtain a communication budget.

As in the [original communication argument](simlayout/syndrome/jupiter/proof.md), at least three network exchanges must occur and at least fourteen network positions must be changed in total. Seven network exchanges exceed the budget. With six exchanges at least one must change multiple network positions, which also exceeds the budget. With three network exchanges, adding a device-only exchange costs too much.

For four and five network exchanges, enumerate price multisets subject to the minimum of fourteen changes. If there is an additional device-only exchange, charge at least its minimum cost and relax the device requirements. Otherwise require each device position to change at least twice. With four exchanges, two one-position exchanges are impossible. Merging the stages across those two boundaries gives three stages each retaining at least seven nonlocal wires, even if both merged boundaries are adjacent. The chain test forbids this. The remaining costs all exceed the budget.

Consequently every challenger has exactly three exchanges. The outer two change every position. If the middle exchange leaves two wires stationary, the eligibility argument of the exchange proof applies regardless of which slots they occupied. The kernel lower bound there cannot be beaten by paying extra to change a different combination of slots. For one stationary position the least possible communication price is 8.382924839936. For no stationary positions it is 32819740389/3906250000.

## One stationary wire

The chain test and the row reflection reduce the possible stationary wires to 35, 36 and 41. For each of these q, the chain test gives safe supersets of the first and last blocked sets. Take all nine-wire subsets of the respective supersets and compute their largest greedy prefix or suffix. A larger prefix or suffix can only broaden the interior eligibility. The checker directly checks every such subset is covered by the retained maximal prefixes and suffixes. It permits extra outer placements after this replacement, a relaxation.

For each pair of retained outer masks, use the chain compatibility test of the exchange proof on the remaining interactions. The two middle blocked sets each contain q and eight further wires. A possible wire must have eight compatible partners on the other side, after excluding itself and q. Iterating this necessary condition and enumerating all surviving choices gives the window families. Checking their coverage by inclusion leaves 48,720 tuples.

The endpoint assignment tables have 24,182 first-stage choices and 4,347 last-stage choices. Integer prices in `total-duals/one-0-*.zlib` and `total-duals/one-1-*.zlib` give a lower small count for each endpoint and each b between zero and 20. Every term is checked against the component catalog. Prices and tolls are bounded before NumPy integer arithmetic.

For the interior use one price vector across the union of the two middle-stage component catalogs. A clique remains a clique across stages, since overlap and precedence in both directions forbid any coexistence. For an endpoint E with small count lower bounds a_E(b), add the correction

    min over E and b of a_E(b) S + b W − sum of prices on E.

Here S and W are the small and six-wire caps. The check also verifies that b above 20 cannot improve the endpoint correction. The total minimum cost bound with this correction leaves exactly (a,b) equal to (65,0), (63,1) or (58,4). At every surviving b the global inequality excludes one fewer small kernel. That fact also rules out using more small kernels at a particular endpoint than its charged lower count while keeping the same total. An additional small kernel there would increase the right side of the corrected inequality by S.

Distribute b between the two endpoints and the interior. For each surviving distribution, test the endpoint corrections for each individual assignment. An endpoint can be dropped if it cannot meet the budget even with the best opposite endpoint. Repeat and then test all remaining pairs, requiring a common route. The checker finds 37,403 possibilities.

For 157 endpoint counts an exhaustive stage search with the debit argument in the exchange proof excludes the charged count. This leaves 17,274 cases. The last price file is a tree of 15 integer records. For a node, take every middle component that could fit one of the common routes of its cases. When there are no sixes in the middle, only columns of width at most five are needed. The checker recomputes clique validity, cap estimates and the interior price bound on the complement of each particular endpoint pair. Every case left at a node is partitioned among its children. No case survives the tree. This excludes the one-stationary possibility.

## Three full exchanges

The general component prices leave only u at most 65 in this case. To obtain the reverse inequality, charge one unit to widths up to five and two units to a six. The checker splits every connected six into a legal prefix and suffix each using at most five wires. Choose one wire to exclude from the prefix and move every contact on that wire and its descendants to the suffix. Some choice always yields a fitting suffix, checked on every group. A disconnected six either has two components of at most four wires or three two-wire components, which fit into two kernels. This reduction preserves the stage and consumes at most the two charged units.

Split a small kernel into its connected components. A connected group of width four or five may also be split into an extreme contact and its remainder if that remainder uses at most three wires. Any further disconnected pieces are separated. The checker verifies these reductions directly on every original connected group. The resulting catalog has 6,946 connected rows. In one unit there can be one width-four or width-five group, one width-three group, one singleton contact of width two, two width-two groups, or a width-two and a width-three group. A disconnected original small kernel uses one of these possibilities as well. Thus an upper price cap per charged unit is

    S = max(h(4), h(5), 2 h(2), h(2) + h(3)).

For a region of contacts R, restrict the ordered components of the schedule to their nonempty intersections with R. Every partial union in this restricted sequence is an ideal of the order on R. Give each intersection Q an integer price p(Q), possibly negative. Starting from zero on the empty ideal, find the minimum sum of such prices along the paths to R, trying every last intersection with an ideal remainder. The minimum z is a lower bound on the corresponding sum in every schedule.

Add these prices to their components and add z to the lower bound. The checker repeats this independently for each of 27 regions in `proof64-bound.zlib`. The regions may overlap because each contributes its own valid additive inequality. The resulting total lower price is 6401144400 and S is 100000002. Their ratio is strictly greater than 64. Hence u is at least 65.

The remaining count pairs are (65,0), (63,1), (61,2), (59,3) and (57,4). Each pair requires exactly 65 units.

## Enumerating the full-exchange windows

The four stages have nine blocked wires each. Adjacent sets are disjoint when every slot changes. We need the disjointness of the two middle sets B and C. We allow the outer sets to overlap their neighbors and ignore any constraint on which slot carries each blocked wire. These relaxations retain every possible challenger.

Write L for the largest greedy prefix before the first exchange, and R for the analogous suffix after the last exchange. The greedy scan admits every available interaction and propagates an obstruction down both outgoing wires when an interaction cannot be admitted. It gives the largest possible prefix in the interaction order, because every obstructed interaction is either incident to a blocked wire or follows an earlier obstructed interaction. Scan backwards for the suffix.

A greedy mask under several blocked wires is the intersection of their single-wire masks. The omitted interactions are the union of the blocked interactions and their descendants, using ancestors in the reversed scan. Process the wires one at a time, retaining masks for each number of blocked wires up to nine. At each step, a mask contained in another mask at equal count can be discarded. All later intersections preserve inclusion, and enlarging L or R can only relax the other stages. The calculation in `total_route.py` leaves 15,988 maximal prefixes and 46,410 maximal suffixes.

Consider the interactions outside L and R. No increasing chain through these interactions can run from a wire of B to a wire of C. Its first interaction would have to be in the third stage or later, its last in the second or earlier. A single interaction can itself be such a chain.

For a fast necessary test, first ignore R. Scan the interactions outside L in order, maintaining the set of possible wire sources of chains reaching each wire. On each interaction, take the union of the two current sets and both endpoints, then assign it to both endpoints. For each wire record the first interaction at which fewer than nine wires remain outside its source set. If the wire belongs to C, that interaction must be in R. Otherwise every chain reaching the interaction also avoids R, since R is a suffix, leaving fewer than nine choices for the nine wires of B. A wire with no such interaction remains possible. At least nine possible wires for C must survive, and the reverse scan with L and R interchanged gives the corresponding test for B.

The checker evaluates all pairs by storing membership in the opposite masks in parallel bit sets. It adds the 42 tests into six bit planes and selects counts at least nine. The row reflection acts on wires as (r,c) ↦ (5−r,c), with the occurrences of each wire pair matched in order. The checker verifies the induced involution on the interactions, preservation of the predecessor relation and closure of both outer families. This reflection preserves all width and order constraints. Retaining one orientation of each pair leaves 30,822 passing outer pairs, each disjoint.

For each such pair, compute the chain compatibility relation directly on the interactions outside L and R. Repeatedly discard wires with fewer than nine compatible distinct partners on the other side. Enumerate the nine-wire subsets of the smaller remaining side. For each fixed choice, all nine-wire subsets of its common, disjoint, compatible partners are considered. This leaves 6,656 outer pairs with 6,652,142 choices in all.

Let P₁ be the greedy prefix extended from L under B, then P₂ its extension under C. In reverse, let S₂ extend R under C, then S₁ extend S₂ under B. The two middle eligibility masks are

    V₁ = P₁ ∩ S₁ minus all interactions touching B
    V₂ = P₂ ∩ S₂ minus all interactions touching C.

These contain every possible middle assignment by the greedy argument. To implement each extension the checker removes the first still-pending interaction on every blocked wire and all its descendants in the scan direction. This is sufficient because all later interactions on that wire descend from that first one.

For a fixed choice of one middle set, the two eligibility masks for a set on the other side are obtained by intersecting its singleton results. For the variable set with fixed starting mask this is the single-wire intersection identity above. For the next extension with fixed blockers, extension also distributes over intersections of starting masks. The pending interactions on each wire form a union, so the loss from the first pending interaction and its descendants is the union of the individual losses. The same argument applies backwards. This accounts for the batched enumeration in `full_routes.py`.

After removing duplicates at each outer pair there are 2,685,512 windows. Where V₁ and V₂ agree, take the union of all corresponding first masks and separately the union of all last masks. This may allow extra assignments but retains every original assignment. The resulting 201,711 windows are tested directly.

The supplementary `proof_audit.py` recomputes the two middle masks by the direct greedy recurrence on all 6,652,142 choices. This check uses one bit per complete placement. It advances the 355 interactions in order or in reverse, propagating each obstruction only on those placements where the interaction remains pending. It compares both the count and the exact set of resulting mask pairs at every screened pair of outer masks.

## Stage prices and integer certificates

For each normalized row, its stage is the stage of the original kernel. It is eligible only if every interaction of the row belongs to the window in that stage. Use one arbitrary integer price for each interaction. For an immediate precedence i before j, a cutoff stage s and a nonnegative integer p, add p to i when placed by stage s and subtract p from j when placed by s. A schedule cannot decrease its total price under this operation.

Next apply the clique tolls and projected region prices described above. Subtract a clique toll from all its rows and charge the toll once against the lower price. Every clique can contribute at most one selected row across the entire schedule. Add the signed projected prices to their rows and their computed minima to the lower price. These operations yield a price for each row in each stage and an integer lower bound L on the price of any schedule.

In a stage choose nonnegative integer caps a and b for rows of width two and three with 2a ≤ S and a + b ≤ S. Charge at most S for either a width-four or a width-five row. By the list of normalized unit patterns, the total price of a schedule using at most 65 units is at most 65 S if every chosen row meets the caps. The checker uses two tests.

1. Set S = floor((L − 1)/65) and exclude from this test every window allowing any row priced above its cap. A surviving window cannot contain a schedule of at most 65 units.
2. Allow some rows to exceed their caps. Choose the smallest S covering the rows of a supplied reference window. With h(w) the maximum price of a width-w row in each stage, including zero as a possible maximum, the required S is the maximum across stages of 2h(2), h(2) + h(3), h(4) and h(5). The checker verifies the chosen caps, so the reference window need not be a physical route.

For the second test let H = L − 1 − 65 S. A row with positive excess e must have an interaction outside the reference mask of its proposed stage. Give it the least such interaction as a label. An interaction appears just once in the schedule. Thus the sum of excesses is bounded by the sum, over labels, of the largest eligible excess for each label. This also holds across stages.

Reject from the second test any window permitting a single excess greater than H. This handles H = 0 completely. Otherwise give each remaining excess an integer charge ceil(31 e/H). The checker adds the largest charge for each label using five bit planes in parallel over windows, rejecting any overflow above 31. With no overflow, the total excess is at most H. A schedule of at most 65 units would therefore cost at most 65 S + H = L − 1 in row prices, contradicting the lower bound.

The optional audit checks every pair of five-bit summands and all 43 possible counts in the nine-wire threshold. For a sample of price records it compares the parallel coverage arithmetic against a scalar implementation. It also replays a sample tree one window at a time, visiting both children separately.

## Splitting on the stage of an interaction

A tree may ask whether interaction i is placed by stage s, with stages numbered from zero. On the early branch remove i and its ancestors from all later masks. On the late branch remove i and its descendants from all earlier masks. Both restrictions follow from precedence. If a window loses every possible stage for any interaction it is impossible on that branch.

At each leaf apply the two price tests to the restricted windows. The split excludes a window only if both children exclude it. A null leaf can only exclude windows already impossible by loss of all stages for some interaction. Different trees are independent. The checker reads their integer records from `full-prices.xz`, recomputes the tests and requires their union to exclude every window.

The price file is an XZ-compressed stream of JSON lines. It stores clique memberships once and uses a dictionary of recurring integer vectors for each region. A region price can be stored literally or as dictionary weights and integer corrections. For each entry the decoder forms the weighted sum, adds 5 × 10⁹, takes floor division by 10¹⁰ and applies the listed corrections. The checker then computes the ideal-path minimum from this decoded vector. It makes no assumption that a dictionary entry encodes a valid bound by itself.

For discovery, a linear program assigned fractional rows to stages under exact cover, stage order, clique and regional constraints. Its dual prices suggested integers for the checker. When those prices were insufficient, a fractional stage assignment suggested a gate on which to split. Nearby windows could often share a tree. The search used floating-point optimization, but the replay needs only the resulting integers, the circuit and the mathematical reductions above.

The release has 6,243 independent trees, 2,541 gate-stage splits and 8,777 price records across 30 regions. The deepest path uses 7 splits.

The complete coverage test rules out 65 or fewer units in every three-full-exchange window. The previous reductions then rule out a strict challenger to the witness total of 11140153930111/1046875000000 model seconds.


## Kernel time among schedules tied on total time

The pinned board orders scores first by time and then by kernel time. Suppose the total equals the witness total but kernel time is smaller. Communication must be strictly greater than the witness communication. The kernel lower bound used for the communication budget still applies, since the proposed kernel time is strictly below the witness kernel time. The exclusions of exchange counts other than three use strict inequalities against this budget. The chain argument rules out fewer than three network exchanges. Thus there are exactly three exchanges in such a tie.

[total_tie.py](total_tie.py) checks the remaining arithmetic directly. It lists all exchange prices by number of network positions changed and subset of device positions changed. It considers all triples with repetition, permitting even triples that could never form a valid path. For each sum greater than the witness communication and at most the witness total, subtract that sum from the witness total. A tie with a smaller kernel time requires one of these residual prices.

Every gate is target-only. A kernel of width w therefore has exact price K(w) = Machine.kernel(w,w). Include every width from zero through the cap c, even when a width cannot be realized. Multiply these prices and the residuals by a common denominator. For each choice of counts b for width c and a for width c−1, write B for their combined price. If there are n remaining kernels, every possible price lies in the interval

    [B + n K(0), B + n K(c−2)].

Each such price differs from the left endpoint by a multiple of the greatest common divisor of K(i) − K(0) over 0 ≤ i ≤ c−2. The three counts range over all nonnegative integers for which the left endpoint does not exceed the largest residual. The checker compares every residual in each interval against this divisibility condition.

On JUPITER there are 23 distinct single-exchange prices and 35 residuals. None of the 7,842 count triples has an interval containing a residual. The minimum kernel time at the optimal total is therefore 2403911453191/1046875000000.
