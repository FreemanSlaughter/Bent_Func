# Weight 544 with an unused phase coordinate

We exclude the first of the [six records](nine544.md), g=249174272. On all seven cuts the four phase polars have rank six. Here q ignores the last free bit h and its sign is bent on the other ten bits. In the notation of [the uniform rank-six proof](class0.md) take D=ΔₕB and E=ΔₕC on ten bits. Both have degree at most three and D+E has degree at most two. Replacing 224 by 238 in the defect bound gives

    7848−30b−27c ≥ c−wt E + wt(D on T=0) + 9 wt(1+D on T=1).

Here wt E≤c and wt(D on T=0)≤b, by counting pairs. Also c≥160, β≥8 by the previous comparison.

If c≥256 then b≤31 and all mₙ vanish. On any cut the C words have fourth parts the corresponding rank-six divided squares, so each weighs at least 64. If E is nonzero then its four sections on eight bits have degree at most two, since the fourth parts of the C words ignore h. Either two sections are nonzero or one has weight at least 128 by the cubic minimum on ten bits. Each varying C word has weight at least 88 by [radical rigidity](last448.md). Thus c≥304, impossible by the displayed inequality.

For c<256 all mₙ are positive. Hence b≥56+8=64. If E=0 then D is quadratic or lower. The word T+D on ten bits has weight at least 256 by [Kasami–Tokura](cubicfactor.md), since its cubic part has no linear factor and uses eight variables. This support dimension follows immediately from independent coordinate contractions. No nonzero linear form multiplies the cubic part to zero, by considering separately terms with three x covectors and with one x covector. The same lower bound on T+D applies when c≥256 and E=0. In all cases with E=0 the inequality requires

    22b+28c+9·256 ≤ 7848.

For c<256 this fails at b=64, c=160. For c≥256 it fails even at b=0.

Suppose E≠0 and c<256. For any cut the four restrictions of E have the same cubic part. With zero cubic part at least two C weights reach 64 or one reaches 128. With nonzero cubic part all vary along h. As in the [invariance test](class0.md), if mₙ and a C weight are at most 60 and one is 32, then both words ignore h. Hence for c<192 we must have mₙ≥64 on every cut. Indeed for mₙ≤60 all four C weights are positive, and in the varying case none can weigh 32. Thus b≥112+8=120, contradicting the displayed inequality at c≥160.

For 192≤c<224 every mₙ is at least 48. Otherwise mₙ=32 forces each C weight to be at least 48 by the mean inequality. In the varying case all reach 64 by invariance. With zero cubic part the total is still at least 2·64+2·48=224. Thus b≥84+8=92, impossible. Finally c≥224 fails already with b≥64. This completes the unused case.
