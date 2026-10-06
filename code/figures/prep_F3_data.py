#!/usr/bin/env python
"""prep_F3_data.py — Figure 3 per-panel source data (a, c, d, e, f) from the on-disk results.

Split out of the retired matplotlib renderer render_F3.py on 2026-10-06: that script also wrote Figure_3.{png,pdf}
and would have overwritten the real figure (rendered by render_F3.R) whenever it was run to refresh these CSVs.
The export is unchanged (same inputs, same columns, same pandas writer)."""
import os
import pandas as pd

SIG = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # signature-pivot/
R = lambda *a: os.path.join(SIG, 'results', *a)
OUT = os.path.dirname(os.path.abspath(__file__)); SD = os.path.join(OUT, 'source_data'); os.makedirs(SD, exist_ok=True)

dm = pd.read_csv(R('determinant_meta.tsv'), sep='\t')
dm[dm.layer == 'transcriptome'].to_csv(os.path.join(SD, 'F3a_determinant_transcriptome.csv'), index=False)
dm[dm.layer == 'proteome'].to_csv(os.path.join(SD, 'F3c_determinant_proteome.csv'), index=False)
pd.read_csv(R('predictive_null.tsv'), sep='\t').to_csv(os.path.join(SD, 'F3d_predictive_null.csv'), index=False)
pd.read_csv(R('predictive_null_ablation.tsv'), sep='\t').to_csv(os.path.join(SD, 'F3e_ablation.csv'), index=False)
pd.read_csv(R('orphan', 'tau_dissociation.tsv'), sep='\t').to_csv(os.path.join(SD, 'F3f_tau.csv'), index=False)
print('F3 source data written: F3a, F3c, F3d, F3e, F3f')
