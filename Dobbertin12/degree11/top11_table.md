# Current upper bounds on w at rank ten, top down

**Work in progress.** Every entry is confirmed by a referee, except where marked: those of (5,0) from top11_rows.md and Theorem 1 of top11_gap.md, and those of (4,1) from Theorem 2 of top11_gap.md. The entries marked † come from [top11_rigid.md](top11_rigid.md) and are not yet refereed. The confirmed values they replace are 848 and 896. The table is that of [r10lp.md](r10lp.md) with the entries changed by [top11_rows.md](top11_rows.md) and [top11_gap.md](top11_gap.md) in bold. Every entry has an exact integer certificate. The bold entries of (5,0) are in [top11_gap.json](top11_gap.json), checked by [check_top11_gap.py](check_top11_gap.py), which improve the values 896 and 944 of [top11.json](top11.json), checked by [check_top11.py](check_top11.py). Those of (4,1) are in [top11_gap41.json](top11_gap41.json), checked by [check_top11_gap41.py](check_top11_gap41.py). The others are in r10lp.json, checked by r10lp_check.py.

| i | j | 992 | 1024 | 1056 |
|---:|---:|---:|---:|---:|
| 0 | 5 | 652 | 640 | 668 |
| 1 | 4 | 704 | 652 | 720 |
| 1 | 5 | 652 | 656 | 692 |
| 2 | 3 | 760 | 640 | 784 |
| 2 | 4 | 692 | 640 | 732 |
| 2 | 5 | 632 | 636 | 676 |
| 3 | 2 | 808 | 644 | 844 |
| 3 | 3 | 736 | 648 | 780 |
| 3 | 4 | 680 | 648 | 724 |
| 3 | 5 | 620 | 644 | 664 |
| 4 | 1 | **844** | 720 | **888** |
| 4 | 2 | 764 | 724 | 808 |
| 4 | 3 | 708 | 728 | 752 |
| 4 | 4 | 656 | 724 | 700 |
| 4 | 5 | excluded | 672 | 628 |
| 5 | 0 | **844**† | 748 | **888**† |
| 5 | 1 | 828 | 768 | 872 |
| 5 | 2 | 716 | 800 | 760 |
| 5 | 3 | 644 | 756 | 704 |
| 5 | 4 | excluded | 676 | 616 |
| 5 | 5 | excluded | excluded | excluded |

Column maxima over the live cells: 844 (was 948), 800, and 888 (was 984), reached in both (5,0) and (4,1). Without the unrefereed entries they are 848 and 896, in (5,0). No cell closes. The bottom-up bounds are w≥588 (balanced) and w≥584 (biased).

Besides (5,0), thirteen cells still have an entry above 700 in some column: (1,4), (2,3), (2,4), (3,2), (3,3), (3,4), (4,1), (4,2), (4,3), (4,4), (5,1), (5,2), and (5,3). See top11_rows.md and top11_gap.md for what was tried on them.
