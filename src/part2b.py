# ME44207 Quantitative Methods for Logistics - Group Assignment Q2
# Group 2: Lykaios Delemarre, Hester Storm, Gideon van Triest, Savino Every
# Part 2b - chance constraint: a route may be at most R_min = mu - sigma * z_alpha long

from gurobipy import *
import numpy as np
import math
import matplotlib.pyplot as plt
from scipy.stats import norm

GEO_FILE = 'data/geo_data.txt'
RANGE_FILE = 'data/range_data.txt'


def read_data(filename):
    data = np.loadtxt(filename)                 # LOC_ID, XCOORD, YCOORD, READYTIME, DUETIME, SERVICETIME
    xc = data[:,1]                              # X-position of nodes (node 0 is the depot)
    yc = data[:,2]                              # Y-position of nodes
    n = len(xc)                                 # Number of nodes
    c = np.zeros((n,n))                         # Distance (= travel time) between nodes
    for i in range(n):
        for j in range(n):
            c[i][j] = math.sqrt((xc[j] - xc[i])**2 + (yc[j] - yc[i])**2)
    return xc, yc, data[:,3], data[:,4], data[:,5], c


def get_routes(x, n, K):
    routes = {}
    for v in range(K):
        routes[v] = []
        for j in range(n):
            if x[0,j,v].X > 0.99:
                routes[v] = [0, j]
        while routes[v] and routes[v][-1] != 0:
            for j in range(n):
                if x[routes[v][-1],j,v].X > 0.99:
                    routes[v].append(j)
                    break
    return routes


def plot_routes(xc, yc, routes, title, plotname):
    styles = ['-', '--', '-.', ':']
    plt.figure(figsize=(6,6))
    plt.title(title)
    plt.xlabel('x-coordinate')
    plt.ylabel('y-coordinate')
    for v in routes:
        if routes[v]:
            plt.plot(xc[routes[v]], yc[routes[v]], 'C%d' % v, linestyle=styles[v % 4],
                     linewidth=2, label='Vehicle %d' % (v+1))
    plt.scatter(xc[1:], yc[1:], c='w', edgecolors='k', zorder=3)
    plt.plot(xc[0], yc[0], c='k', marker='s', markersize=9)
    for i in range(1, len(xc)):
        plt.annotate(str(i), (xc[i], yc[i]), textcoords='offset points', xytext=(6,6))
    plt.axis('equal')
    plt.grid(alpha=0.3)
    plt.legend()
    plt.savefig('output/' + plotname, dpi=200, bbox_inches='tight')
    plt.close()
    print('\nPlot saved: output/' + plotname)


# Model of part 1a, the numbers (1) - (11) are the equation numbers of our formulation
#   K  = number of vehicles
#   R  = maximum distance of a route: mean range in part 1, R_min,alpha in part 2
#   tw = False: without time windows (only the opening hours of the depot remain)
def solve_vrp(filename, K, R, tw, title, plotname):
    xc, yc, ready, due, service, c = read_data(filename)
    if not tw:
        ready[1:] = ready[0]
        due[1:] = due[0]

    n = len(xc)
    N = range(n)                                # Nodes, 0 = depot and N[1:] = pickup locations
    V = range(K)                                # Vehicles
    MN = n                                      # Big-M for the number of nodes
    MT = max(due)                               # Big-M for the time

    model = Model('VRPTW')

    ## Decision variables
    x = {}                                      # 1 if vehicle v drives from i to j
    for i in N:
        for j in N:
            for v in V:
                x[i,j,v] = model.addVar(vtype=GRB.BINARY)
    z = {}                                      # 1 if node i is assigned to vehicle v
    for i in N:
        for v in V:
            z[i,v] = model.addVar(vtype=GRB.BINARY)
    t = {}                                      # start of service at node i for vehicle v
    for i in N:
        for v in V:
            t[i,v] = model.addVar(vtype=GRB.CONTINUOUS, lb=0)

    ## Objective (1): total distance
    model.setObjective(quicksum(c[i,j]*x[i,j,v] for i in N for j in N for v in V), GRB.MINIMIZE)

    ## Constraints
    for i in N[1:]:
        model.addConstr(quicksum(z[i,v] for v in V) == 1)                               # (2)
    for v in V:
        model.addConstr(quicksum(z[j,v] for j in N[1:]) <= (MN-1)*z[0,v])               # (3)
        for i in N:
            model.addConstr(quicksum(x[i,j,v] for j in N) == z[i,v])                    # (4)
        for j in N:
            model.addConstr(quicksum(x[i,j,v] for i in N) == z[j,v])                    # (5)
        model.addConstr(quicksum(c[i,j]*x[i,j,v] for i in N for j in N) <= R)           # (6)
        for i in N:
            model.addConstr(x[i,i,v] == 0)                                              # (7)

        # Time
        for j in N:
            model.addConstr(t[j,v] >= (ready[0] + c[0,j])*z[j,v])                       # (8)
        for i in N[1:]:
            model.addConstr(t[i,v] >= ready[i]*z[i,v])                                  # (9)
        for i in N:
            model.addConstr(t[i,v] <= due[i]*z[i,v])                                    # (10)
        for i in N[1:]:
            for j in N:
                if i != j:
                    model.addConstr(t[i,v] - t[j,v] + (MT + service[i] + c[i,j])*x[i,j,v] <= MT)  # (11)

    model.update()
    model.setParam('OutputFlag', False)
    model.Params.timeLimit = 1800
    model.optimize()

    ## Results
    print('\n' + 78*'=' + '\n' + title + '\n' + 78*'=')
    if model.SolCount == 0:
        print('No feasible solution found with %d vehicles and range %.2f (%.2f s)' % (K, R, model.Runtime))
        return None

    routes = get_routes(x, n, K)
    print('Total distance     : %.2f' % model.objVal)
    print('Vehicles used      : %d of %d' % (sum(1 for v in V if routes[v]), K))
    print('Range per vehicle  : %.2f' % R)
    print('Computational time : %.2f s (gap %.2f %%)' % (model.Runtime, 100*model.MIPGap))
    for v in V:
        if routes[v]:
            print('\nVehicle %d: %s' % (v+1, ' - '.join(str(i) for i in routes[v])))
            print('  location  visit time  distance driven  remaining range')
            driven = 0
            for k in range(1, len(routes[v])):
                i = routes[v][k]
                driven = driven + c[routes[v][k-1],i]
                print('  %8s %11.2f %16.2f %16.2f' % (i if i != 0 else 'depot', t[i,v].X, driven, R - driven))
        else:
            print('\nVehicle %d: not used' % (v+1))

    plot_routes(xc, yc, routes, '%s\ntotal distance %.2f' % (title, model.objVal), plotname)
    return model.objVal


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
