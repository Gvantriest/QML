# ME44207 Quantitative Methods for Logistics - Group Assignment Q2
# Group 2: Lykaios Delemarre, Hester Storm, Gideon van Triest, Savino Every
# Part 2b - chance constraint: a route may be at most R_min = mu - sigma * z_alpha long
from common import *
from scipy.stats import norm

ranges = np.loadtxt(RANGE_FILE, usecols=1)
mu = np.mean(ranges)
sigma = np.sqrt(((ranges - mu)**2).sum() / len(ranges))
print('mu = %.2f, sigma = %.2f' % (mu, sigma))

summary = []
for case in ('with', 'without'):
    for alpha in (0.50, 0.75, 0.90, 0.99):
        R_min = mu - sigma * norm.ppf(alpha)
        total = solve_vrp(GEO_FILE, 3, R_min, case == 'with',
                          'Part 2b - alpha = %.2f, %s time windows' % (alpha, case),
                          'part2b_alpha%.2f_%s_tw.png' % (alpha, case))
        summary.append((case, alpha, R_min, total))

print('\n' + 78*'=' + '\nSummary Part 2b\n' + 78*'=')
print('time windows   alpha   range limit   total distance')
for case, alpha, R_min, total in summary:
    print('%-12s %7.2f %13.2f %16s' % (case, alpha, R_min, 'infeasible' if total is None else '%.2f' % total))
