# Quick check: do the NGSadmix K = 2-3 clusters still follow the July 2009 libraries after repeat masking? (unrelated 150)
# Best run per K = highest 'best like' among the finished runs; compares the unmasked and the masked (rmask) runs.
import sys, glob, os, re, numpy as np
D = sys.argv[1]
S = 'Satt_GOMxATL_unrel_150'
ids = [l.strip().split('/')[-1].replace('_clipped_realigned.bam', '') for l in open(D + '/bams_' + S + '.txt') if l.strip()]
jul = {'8Satt119','8Satt100','8Satt092','8Satt077','8Satt123','8Satt099','8Satt108','8Satt095','8Satt101','8Satt096'}
isj = np.array([i in jul for i in ids])
print('animals:', len(ids), ' July 2009 group found:', isj.sum(), 'of 10')
for lab, sub in [('UNMASKED', 'ngsadmix'), ('MASKED (rmask)', 'ngsadmix_rmask')]:
    for K in (2, 3):
        runs = []
        for lg in glob.glob('%s/%s/%s/%s_K%d_rep*.log' % (D, sub, S, S, K)):
            m = re.search(r'best like=(\S+)', open(lg).read())
            q = lg[:-4] + '.qopt'
            if m and os.path.exists(q): runs.append((float(m.group(1)), lg))
        if not runs: print('\n%s K=%d: no finished runs' % (lab, K)); continue
        like, lg = max(runs)
        Q = np.loadtxt(lg[:-4] + '.qopt')
        assert Q.shape == (len(ids), K), 'qopt size does not match the BAM list'
        print('\n===== %s K=%d  best of %d finished runs: %s (like %.1f)' % (lab, K, len(runs), os.path.basename(lg)[:-4], like))
        for c in range(K):
            pure = np.where(Q[:, c] >= 0.95)[0]
            print('cluster %d: mean Q July 2009 %.2f vs others %.2f | pure (Q >= 0.95): %d animals, %d of them July 2009' %
                  (c + 1, Q[isj, c].mean(), Q[~isj, c].mean(), len(pure), isj[pure].sum()))
            if 0 < len(pure) <= 20: print('   pure:', ' '.join(ids[i] + ('*' if isj[i] else '') for i in pure))
