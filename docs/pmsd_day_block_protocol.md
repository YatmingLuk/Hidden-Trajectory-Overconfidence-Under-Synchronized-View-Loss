# D2: site/day resampling and fixed simultaneous family

The next direct implementation gate is S7/S9 inference, not more examples
from an unqualified corpus. Before scoring the fixtures, freeze:

1. Input contains one independently referenced truth, one synchronized
   interval, and all legal intervals for one sign per trip/reporting
   cell. Average offsets before trips. One participant maps to one
   collection date and site. Use the complete site-specific day frame,
   not merely days supporting a favorable cell.
2. Sample site days with replacement at least 20,000 times, sharing the
   identical draws across all its cells, metrics, and models. Include
   missing cells in the family size. Recompute all means and the
   width-error cross-product within every replicate. No refitting.
3. Fixed family includes the six arm means, their three paired
   differences, two arm-vs-nominal coverage differences, and the
   cross-product per declared reporting cell. Use the card's two-sided
   Bonferroni percentile tails. A single empty replicate, inadequate
   distinct days, insufficient tail resolution, or an upstream validity
   gate failure means intervals unavailable. Preserve descriptive
   scores when available. Do not classify unavailable estimates.
4. Fixtures deliberately vary offsets per trip and trips per day,
   include exactly identical reporting cells to check shared draws,
   leave a declared cell empty, and leave some site days without cell
   support. They verify mechanics, not the independence of field days,
   threshold selection, or empirical evidence.
