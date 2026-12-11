# Quick check: did the repeat mask remove the July 2009 PCA axis? (unrelated 150; old vs rmask .cov)
import os, sys, numpy as np
D = sys.argv[1]
ids = [l.strip().split('/')[-1].replace('_clipped_realigned.bam', '') for l in open(D + '/bams_Satt_GOMxATL_unrel_150.txt') if l.strip()]
jul = {'8Satt119','8Satt100','8Satt092','8Satt077','8Satt123','8Satt099','8Satt108','8Satt095','8Satt101','8Satt096'}
isj = np.array([i in jul for i in ids])
print('animals:', len(ids), ' July 2009 (top-PC1 group before masking) found:', isj.sum(), 'of 10')
for lab, f in [('BEFORE (unmasked)', 'pcangsd_autosomes_Satt_GOMxATL_unrel_150.cov'),
               ('AFTER (rmask)', 'pcangsd_autosomes_rmask_Satt_GOMxATL_unrel_150.cov'),
               ('rmask + TRANSVERSIONS ONLY', 'pcangsd_autosomes_rmask_tv_Satt_GOMxATL_unrel_150.cov')]:
    if not os.path.exists(D + '/pcangsd/' + f): print('(not found, skipped:', f + ')'); continue
    C = np.loadtxt(D + '/pcangsd/' + f)
    assert C.shape == (len(ids), len(ids)), 'cov size does not match the BAM list'
    val, vec = np.linalg.eigh(C); o = np.argsort(val)[::-1]; val, vec = val[o], vec[:, o]
    print('\n=====', lab, f)
    for k in range(3):
        s = vec[:, k] * (1 if vec[isj, k].mean() >= 0 else -1)   # sign: July 2009 at the positive end
        top = np.argsort(-s)[:12]
        print('PC%d %.2f%% | mean score July 2009 %.3f vs others %.3f | July 2009 in top 12: %d' %
              (k + 1, 100 * val[k] / val.sum(), s[isj].mean(), s[~isj].mean(), isj[top].sum()))
        print('   top 12:', ' '.join(ids[i] + ('*' if isj[i] else '') for i in top))
