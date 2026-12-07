# F023 fraction note (operator / exact arithmetic, no new theorem)

Recorded 2026-12-07 00:57 Asia/Shanghai. This is a typographical correction, not a new mathematical discovery. Do not spend research budget re-proving F023.

Qualitative conclusion of F023 stands: on the unsmoothed F015 orbit with eta=99/50 and x0=(0,0), one has delta_0<delta_1<delta_2 but delta_3<delta_2. This is not an exclusion of length->=3 blocks for general coupled higher-dimensional functions. Do not keep iterating this same orbit.

Exact checks (Python fractions):

- The F023 recurrence for x4 is correct:
  x4 = (474044769/625000000, -570608577/625000000).
- p4 = (1, x4_2) lies on the edge a=1, and the projection certificate points the right way.
- The displayed difference x4-p4 in the F023 writeup is typographically wrong: it says -241555231/625000000.
  The correct first coordinate is
  474044769/625000000 - 1 = -150955231/625000000.
- The later published F023 values already equal the values computed from this correct difference:
  f(x4) = (1/2)(150955231/625000000)^2 = 22787481766263361/781250000000000000,
  delta_3 = 86281612501961639/781250000000000000,
  delta_2 - delta_3 = 34066343854813361/781250000000000000 > 0.
- The alternative numerators 58348929623463361, 50720164644761639, and 69627791712013361 equal the result of substituting the typo 241555231 into (1/2)(x4-p4)^2 (since 241555231^2 = 58348929623463361) and then adjusting delta_3 and the gap. Those replacements should not replace the published later fractions.

Do not hand-edit KNOWLEDGE.md. Do not cite the typo -241555231/625000000 as a value. The published f(x4), delta_3, and delta_2-delta_3 may still be used; they match the correct difference.
