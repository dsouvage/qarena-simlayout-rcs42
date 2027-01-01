# Exact minimum communication for the 42-qubit RCS exchange instances

The two [QArena simlayout](https://qarena.ai/b/simlayout) instances share the public 6 × 7 circuit with 20 cycles, seed 1, and circuit SHA-256 `3f24ce351b867e5c9c33defe2ce3c669b34ce70ac4d6e8708f678f85e96b6da7`. The following lower bounds apply to every valid schedule, including those with arbitrary device-only exchanges. Both are attained.

| Instance | Exact minimum communication | Model seconds |
| --- | ---: | ---: |
| sl-rcs42-J | 3259791969 / 390625000 | 8.34506744064 |
| sl-rcs42-F | 3289893879 / 390625000 | 8.42212833024 |

The claim is limited to the primary exchange score. Kernel time breaks ties on each exchange record and remains open. The bounds also apply to the communication component of the two corresponding total-time records.

## Interaction chains

Keep only the 355 two-target fSim gates. An interaction chain is an increasing sequence of these gates in circuit order, with consecutive gates sharing a wire. Each fSim gate forms a separate run on each wire, so the verifier requires every such chain to execute in order. A chain can be marked on several wires. The marked interaction indices must be nondecreasing and each marked interaction must touch the corresponding wire. A single interaction can serve as more than one mark.

Partition the schedule into consecutive stages. If every wire in \(B_i\) is nonlocal throughout stage \(i\), there cannot be a chain marked in order on wires \(q_i\in B_i\), one mark for every stage. Indeed, the first marked gate cannot run in the first stage. If the preceding mark must run after the preceding stage, the next mark cannot run earlier, and it also cannot run in its own stage. This forces the last mark past the end.

The [finite check](proof.py) first determines, for each ordered pair \(a,b\), the set \(M[a,b]\) of wires \(c\) for which **no** chain can be marked on \(a,b,c\). Start with \(S=\{a\}\) and \(T=\varnothing\). Visit the 355 interactions in order. For each edge \(e\), add both endpoints to \(S\) if \(e\) meets \(S\). Add both endpoints to \(T\) if \(e\) meets \(T\), or if it meets \(S\) and contains \(b\). The first propagation records chain endpoints reachable from a mark at \(a\). The second continues from a mark at \(b\), allowing the first two marks to coincide. The complement of \(T\) is \(M[a,b]\).

Every \(M[a,a]\) is empty. Thus every ordered pair is linked by a chain. No nonlocal position can change its wire at most once, since otherwise that wire is fixed before the switch and another is fixed afterwards, contradicting the chain test for two stages. With zero changes the same argument uses the same wire for both stages. In particular every one of the seven network positions and every device position must change at least twice.

## A test for three sets of wires

For three sets \(A,B,C\), require that every triple \(a\in A,b\in B,c\in C\) satisfies \(c\in M[a,b]\). Fix one of the three sets to a specified \(T\) and require both others to have at least \(k\) wires. Permute the indices to put \(T\) first. For each \(y\) in the second position, intersect its permitted third-wire masks over all \(x\in T\). There must be \(k\) distinct choices of \(y\) whose masks have at least \(k\) common bits. The script tests this directly, pruning when the current intersection is too small. It first tests each singleton, then the pairs and triples of surviving wires. If a set is impossible, so is every superset. Results below give all surviving singletons and pairs.

| \(k\) | Position of \(T\) | Singleton wires | Pairs |
| ---: | ---: | --- | --- |
| 7 | 1 | 6, 13, 34, 41 | {6,13}, {34,41} |
| 7 | 2 | 0, 1, 6, 35, 36, 41 | {0,1}, {35,36} |
| 7 | 3 | none | none |
| 9 | 1 | none | none |
| 9 | 2 | 0, 1, 6, 35, 36, 41 | {0,1}, {35,36} |
| 9 | 3 | none | none |

No tested triple survives in any row.

Let \(p\) be the number of exchanges changing at least one network position. These partition the kernels into \(p+1\) stages with seven fixed nonlocal wires each. The third row rules out \(p\le 2\), since even three stages with seven fixed wires each are impossible. Empty stages are allowed.

Suppose \(p=3\). For two adjacent stages, each unchanged network wire stays nonlocal through both. Merge these stages into one and take \(T\) to be their unchanged wires. The other two stages have seven fixed wires each. The first three rows imply that the numbers of network positions changed by the three exchanges are at least 5, 5, 7, respectively. If there are no device-only exchanges, each stage has at least nine fixed wires. Apply the same argument to unchanged positions of either kind using the last three rows. It follows that the first and third exchanges change every position, and that the middle one can leave at most two positions unchanged.

## Exact costs

Write \(d=2\) for JUPITER and \(d=3\) for Frontier. The official cost \(f(h,m)\) depends on the number \(h\) of network positions changed and the mask \(m\) of device positions changed. The script evaluates all nonempty pairs in the pinned machine model with exact fractions.

* For \(p\ge 6\), six times the cheapest network exchange exceeds the claimed minimum.
* For \(p=4,5\), sum the costs with a small dynamic program over the number of exchanges, the total count of changed network positions capped at 14, and the counts for each device position capped at 2. Start with all counts zero and cost zero. For each nonempty network exchange add \(h\) and the bits of \(m\) to the counts, add \(f(h,m)\) to the cost, and keep the minimum for each state. Without device-only exchanges every count must reach its cap. With device-only exchanges drop the device-count constraints and add the cost of the cheapest such exchange. Both are relaxations, since an actual plan must change each position twice.
* For \(p=3\) with a device-only exchange, pay for two exchanges with \(h\ge 5\), one with \(h=7\), and at least one device-only exchange.
* For \(p=3\) without a device-only exchange, pay twice the full exchange and once the minimum over all \(h+|m|\ge 7+d-2\).

The resulting lower bounds are given in model seconds below. The script checks the inequalities exactly.

| Case | JUPITER | Frontier |
| --- | ---: | ---: |
| 5 network exchanges | 9.698054614784 | 9.79238008 |
| 4 network exchanges | 8.363996140288 | 8.43544148288 |
| 3 plus device-only exchange | >8.5248 | 8.44008293888 |
| 3 with no device-only exchange | 8.34506744064 | 8.42212833024 |

In the last row the two outer exchanges change all seven network positions and all device positions. The middle exchange changes five network positions and all device positions. Accepted schedules attaining these costs close the lower bound.

## Reproduction

Run the following from `QArena/simlayout` using the standard library and the downloaded official bundle. The script also accepts no arguments to check just the lower bounds.

```powershell
python -I -B syndrome/jupiter/proof.py syndrome/jupiter/projected.json data/dsouvage-80.json
```

The JUPITER witness projects [dsouvage #80](https://qarena.ai/b/simlayout/s/80) to two device bits. The Frontier witness is #80 itself, adapted from [clearspring3 #76](https://qarena.ai/b/simlayout/s/76). Both public sources are [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The proof uses only the circuit and cost model, independent of those witnesses.
