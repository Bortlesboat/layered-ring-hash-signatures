# Prior art for the layered-ring few-time signature

No paper found in this search builds a hash-based signature on a stack of rings with fixed per-layer offsets, and none analyses reuse of such a structure. Three bodies of work come close enough that the paper should cite them. The 1996 Bleichenbacher and Maurer graph family, which could not be read when these notes were first written, has since been read; see the update at the end.

## Graph-based one-time signatures

The general idea of a signature whose public key is computed from the secret key through an arbitrary directed acyclic graph is thirty years old. [Bleichenbacher and Maurer 1994](https://doi.org/10.1007/3-540-48658-5_9) (not read in full) set up the model and present it as a unification of Lamport, Winternitz, Merkle and others. [Bleichenbacher and Maurer 1996](https://doi.org/10.1007/BFb0034843) (not read in full) then compare graph shapes by message bits per key-generation hash. Its abstract reports a ceiling of about 0.416 for trees and a family of non-tree graphs reaching 0.476. That non-tree family is the one place in the older literature where a regular layered graph with shared nodes could already appear, and its shape is not described in any text this search could open. [Hevia and Micciancio 2002](https://doi.org/10.1007/3-540-36178-2_24) supply the security argument for the model, and [Dods, Smart and Stam 2005](https://doi.org/10.1007/11586821_8) (not read in full) discuss implementing such schemes. All of this line is one-time: the efficiency measure and the antichain condition say nothing about a key that signs several times, which is the whole point of the ring.

## Recent few-time signatures

Shared nodes in a few-time signature appear to start with BGS-CC. [Ren and Yu 2026](https://eprint.iacr.org/2026/2502) describe their own scheme as moving from the tree model to a DAG, and credit the DAG formulation itself to Bleichenbacher and Maurer. Their graph is layers of small Merkle trees with shared roots, which is the structure the ring removes. The closest independent work is CUTS, by [Judd, Tajan, Deegan and Akal 2026](https://eprint.iacr.org/2026/2455) (not read in full): a single binary tree of hash chains in which the message selects nodes and chain positions under a fixed sum, with a coverage bound after b signatures. It overlaps with the ring in two ingredients, the fixed-sum chain positions and the coverage analysis under reuse, but its abstract describes a tree, with no node shared between parents. It should be cited beside BGS-CC.

## The same topology outside signatures

The ring's wiring is a known network shape used for a different purpose. Stream authentication over lossy networks arranges packets in rows and about log2(rows) columns and links them by embedded hashes so that every packet has two independent routes to one conventionally signed packet ([Zhang, Apostolopoulos, Sun, Wee and Wong 2007](https://doi.org/10.1109/ICIP.2007.4379536)). That is a butterfly graph, and the ring with offsets that halve per layer is a butterfly wrapped onto the integers modulo a prime. In that work an edge only carries a hash for loss tolerance. Nothing is revealed as a signature, no chains are used, and there is no reuse question. It is a precedent for the topology and not for the scheme.

## Open points

Whether the 1996 non-tree family is itself a layered lattice with two parents and two children per node is unresolved, and it decides how the novelty claim should be worded: "new graph shape" if it is not, "known shape, new use as a few-time signature with chain depths" if it is. The few-time use, the halving schedule and the reuse analysis look new either way.

Coverage: the search was by web and ePrint queries only, with no citation-index connector, so the forward step from the 1994 to 2002 papers rests on what the queries returned, and the reference list of the BGS-CC paper could not be walked because its PDF was not reachable. The papers I did read came to me as an automatic summary of their text, not the text itself.

## Update, 6 December 2026: the 1996 graph

The ASIACRYPT '96 paper was read in the authors' copy at [crypto.ethz.ch](https://crypto.ethz.ch/publications/BleMau96b.html). Its Section 6 and Figure 2 give the best known construction: graphs of n blocks of 12 vertices, each block three chains of length four, connected to the next block periodically, in which a signature pattern takes one vertex from each of the three chains of each block. The efficiency converges to 0.476, against the tree bound of about 0.416. The graph is three chains wide and is analysed for one signature. It is a periodic layered graph with two-input nodes, but not a ring of free width with an offset schedule, so the novelty claim is worded as "known kind of shape, new use as a few-time signature with chain depths", which is what the paper's Section 7 says.
