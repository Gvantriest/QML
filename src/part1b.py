# ME44207 Quantitative Methods for Logistics - Group Assignment Q2
# Group 2: Lykaios Delemarre, Hester Storm, Gideon van Triest, Savino Every
# Part 1b - deterministic range: 3 vehicles, range = mean of the monthly ranges

from common import *

R = np.mean(np.loadtxt(RANGE_FILE, usecols=1))

solve_vrp(GEO_FILE, 3, R, True, 'Part 1b - with time windows', 'part1b_with_tw.png')
solve_vrp(GEO_FILE, 3, R, False, 'Part 1b - without time windows', 'part1b_without_tw.png')
