# Data provenance and why the weights are held back

A hemolysis model is trained on measured peptides. The sources the BioQ service's model was fitted on, and what we know about their terms (December 2026, our reading):

| Source | What it gives | Terms as we read them |
|---|---|---|
| DBAASP | HC50 and cytotoxicity measurements | Free to use without restriction, with attribution (Pirtskhalava et al., NAR 2021). Acknowledged in [NOTICE](NOTICE). |
| Hemolytik 2 | hemolytic activity records | **Two statements that conflict**: CC BY 4.0 in one place, GPL-3.0-only in another. Written confirmation from the authors is pending. |
| HemoPI 2 (cross-validation set) | labelled hemolytic / non-hemolytic peptides | Data terms not stated; the software is GPL-3.0. Written confirmation from the authors is pending. |
| TIGER and other third-party sets | extra labelled peptides | Used for evaluation and pooling; terms to be confirmed per set. |

A model's weights are a derivative of its training data. Until the providers whose terms are unclear or conflicting confirm that a derived model may be released under Apache-2.0, we do not publish the service's weights. We would rather hold them back than publish something a downstream user cannot safely use.

What you can do now: train on data you are entitled to use (the recipe is in `biotox/train.py`), for example DBAASP alone, which asks only for attribution. That gives you the same architecture and hyper-parameters, not the same weights, and you should expect different numbers; measure them with `eval/bands.py`.

When the providers answer, the plan is to publish the weights with a model card update and the fidelity check against the service.
