# ME44207 Quantitative Methods for Logistics - Group Assignment Q2
# Group 2: Lykaios Delemarre, Hester Storm, Gideon van Triest, Savino Every
# Part 3b and 3c - two-stage stochastic model with emergency charging

from gurobipy import *
import numpy as np
import math
import matplotlib.pyplot as plt

GEO_FILE = 'data/geo_data.txt'
GEO_FILE_LARGE = 'data/geo_data_large.txt'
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


# Model of part 3a, the numbers (1) - (11) are the equation numbers of our formulation
#   K  = number of vehicles, P = penalty per emergency recharge
#   tw = False: without time windows (only the opening hours of the depot remain)
def solve_emergency(filename, K, P, tw, title, plotname):
    xc, yc, ready, due, service, c = read_data(filename)
    if not tw:
        ready[1:] = ready[0]
        due[1:] = due[0]
    months = np.loadtxt(RANGE_FILE, usecols=0, dtype=str)
    R = np.loadtxt(RANGE_FILE, usecols=1)       # Range in every month (scenario)

    n = len(xc)
    N = range(n)                                # Nodes, 0 = depot and N[1:] = pickup locations
    V = range(K)                                # Vehicles
    M = range(len(R))                           # Months
    p = 1 / len(R)                              # Every month is equally likely
    MN = n                                      # Big-M for the number of nodes
    MT = max(due)                               # Big-M for the time

    model = Model('VRP_emergency_charging')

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
    r = {}                                      # emergency recharges of vehicle v in month m
    for v in V:
        for m in M:
            r[v,m] = model.addVar(vtype=GRB.INTEGER, lb=0)
    t = {}                                      # start of service at node i for vehicle v
    for i in N:
        for v in V:
            t[i,v] = model.addVar(vtype=GRB.CONTINUOUS, lb=0)

    ## Objective (1): total distance + expected penalty
    model.setObjective(quicksum(c[i,j]*x[i,j,v] for i in N for j in N for v in V)
                       + quicksum(p*P*r[v,m] for v in V for m in M), GRB.MINIMIZE)

    ## Constraints
    for i in N[1:]:
        model.addConstr(quicksum(z[i,v] for v in V) == 1)                               # (2)
    for v in V:
        model.addConstr(quicksum(z[j,v] for j in N[1:]) <= (MN-1)*z[0,v])               # (3)
        for i in N:
            model.addConstr(quicksum(x[i,j,v] for j in N) == z[i,v])                    # (4)
            model.addConstr(quicksum(x[j,i,v] for j in N) == z[i,v])                    # (5)
            model.addConstr(x[i,i,v] == 0)                                              # (7)
        length = quicksum(c[i,j]*x[i,j,v] for i in N for j in N)
        for m in M:
            model.addConstr(r[v,m] >= length / R[m] - 1)                                # (6)

    for v in V:                                 # Time
        for i in N:
            model.addConstr(t[i,v] >= (ready[0] + c[0,i])*z[i,v])                       # (8)
            model.addConstr(t[i,v] <= due[i]*z[i,v])                                    # (10)
        for i in N[1:]:
            model.addConstr(t[i,v] >= ready[i]*z[i,v])                                  # (9)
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
        print('No feasible solution found (%.2f s)' % model.Runtime)
        return

    routes = get_routes(x, n, K)
    distance = sum(c[i,j]*x[i,j,v].X for i in N for j in N for v in V)
    recharges = sum(round(r[v,m].X) for v in V for m in M)
    print('Total distance      : %.2f' % distance)
    print('Vehicles used       : %d of %d' % (sum(1 for v in V if routes[v]), K))
    print('Emergency recharges : %d in the 12 monthly scenarios' % recharges)
    print('Expected penalty    : %.2f' % (p*P*recharges))
    print('Objective           : %.2f' % model.objVal)
    print('Computational time  : %.2f s (gap %.2f %%)' % (model.Runtime, 100*model.MIPGap))

    print('\nRoutes and recharges per month:')
    print('  vehicle  distance  ' + ' '.join(name[:3] for name in months) + '  route')
    for v in V:
        if routes[v]:
            s = '  %-7d %9.2f  ' % (v+1, sum(c[i,j]*x[i,j,v].X for i in N for j in N))
            for m in M:
                s = s + '%3d ' % round(r[v,m].X)
            print(s + ' ' + ' - '.join(str(i) for i in routes[v]))

    plot_routes(xc, yc, routes, '%s\ntotal distance %.2f' % (title, distance), plotname)

# Part 3b: default instance, 3 vehicles, with and without time windows
for case in ('with', 'without'):
    for P in (10, 60, 200):
        solve_emergency(GEO_FILE, 3, P, case == 'with',
                        'Part 3b - penalty = %d, %s time windows' % (P, case),
                        'part3b_P%d_%s_tw.png' % (P, case))

# Part 3c: large instance, 5 vehicles, with time windows
for P in (10, 60, 200):
    solve_emergency(GEO_FILE_LARGE, 5, P, True,
                    'Part 3c - penalty = %d, large instance, with time windows' % P,
                    'part3c_P%d_with_tw.png' % P)
