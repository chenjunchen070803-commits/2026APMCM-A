# Eastern-region result in the supplied reference paper

The user-supplied 38-page PDF `YL01：2026亚太赛APMCM-A题成品论文.pdf` reports **overall** results for a test set of 150 chips: Random Forest IoU 0.479, F1 0.587, Cohen kappa 0.512, signed area bias -6.1%, area R2 0.906 (Table 4, printed p.12). Section 4.3 (printed p.9) describes an inundation-fraction-stratified 700/150/150 train/validation/test split, with no geographic East/West split.

No standalone Eastern or Western identification accuracy is reported in that document. Its description of Hengzhou as being in *eastern Nanning* is geographic background, not an East-region score on the training dataset.

In our own *development* set (not the reference paper's test set), enhanced RF IoU is 65.00% for 45 Eastern chips and 26.74% for 65 Western chips. Cross-study accuracy comparisons are not matched because splits and averaging schemes differ.

The original reference manuscript reports F1=0.587 and IoU=0.479, which do not satisfy the pooled binary relation F1=2 IoU/(1+IoU). Macro or other averaging may explain this, but no comparable evaluation convention is established in the supplied text; do not treat either figure as directly commensurate with ours.
