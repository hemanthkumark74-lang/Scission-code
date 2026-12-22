# Scission: code to reproduce the paper's results

Paper: "An Exact Integer Edge-Deletion Invariant for Strongly Regular Graphs"
(Hemanth Kumar K, Ruby Salestina M, Hanan Ahmed).

Needs: Python 3.9+, numpy, networkx, pynauty (`pip install numpy networkx pynauty`).

## Files
- scission.py : phi_bt (three independent methods), Sc profile, del_sc (the fingerprint), edge-orbit speed-up.
- graphs.py : Rook, Shrikhande, T(n), Chang graphs, Paley, Latin square graphs.
- checks.py : self-tests (about 1 minute). Output: expected_output_checks.txt.
- latin_groups.py N : Latin square graphs of the groups of order N (8, 9, 10, 12), as in Table 3 of the paper.
- order8_table.py : all 11,117 connected graphs on 8 vertices (Table 4 of the paper).
- table3_centralities.py : PageRank (alpha 0.85), betweenness, Katz (alpha 0.1) rows of Table 4 of the paper.
- srg_family.py FILE.g6 : pairwise test for any file of graph6 graphs (for example Spence's SRG(40,12,2,4) list).
- wl_check.py : folklore 2-WL and 3-WL on Rook 4x4 and Shrikhande.

## Definition in one line
phi_bt(C) = sum over unordered vertex pairs {u,v} of beta(u,v). beta(u,v) is the smallest, over all u-v paths,
of the largest degree among the inner vertices of the path. beta = 0 if u,v are adjacent.

## Hand check
K_{3,3} minus one edge gives phi_bt = 19. K_{2,3} gives 11. (So phi_bt is not constant on 2-connected graphs.)

## License
MIT (see LICENSE).

## Not included
The SRG(40,12,2,4) graph data come from Ted Spence's page; download them and run srg_family.py.
