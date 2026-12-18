# ME44207 Quantitative Methods for Logistics - Group Assignment Q2
# Group 2: Lykaios Delemarre, Hester Storm, Gideon van Triest, Savino Every
# Part 3d - our own recourse strategy: recharging at charger nodes
# Large instance, 5 vehicles, with time windows

from gurobipy import *
import numpy as np
import math
import matplotlib.pyplot as plt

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


def plot_routes(xc, yc, routes, title, plotname, chargers=[]):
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
    if chargers:
        plt.scatter(xc[chargers], yc[chargers], c='gold', edgecolors='k', marker='*', s=250,
                    zorder=4, label='Charger')
    for i in range(1, len(xc)):
        plt.annotate(str(i), (xc[i], yc[i]), textcoords='offset points', xytext=(6,6))
    plt.axis('equal')
    plt.grid(alpha=0.3)
    plt.legend()
    plt.savefig('output/' + plotname, dpi=200, bbox_inches='tight')
    plt.close()
    print('\nPlot saved: output/' + plotname)


P_TC = 1                                        # Penalty per unit of charging time
P_TU = 1                                        # Penalty per unit of fixed time at a charger
T100 = 90                                       # Time to charge a vehicle from empty to full
TU = 10                                         # Fixed time to start and end the use of a charger
RN = 22                                       # Maximum number of charger nodes
K = 5                                           # Number of vehicles (as in part 3c)
title = 'Part 3d - charger nodes, large instance, with time windows'


xc, yc, ready, due, service, c = read_data(GEO_FILE_LARGE)
months = np.loadtxt(RANGE_FILE, usecols=0, dtype=str)
R = np.loadtxt(RANGE_FILE, usecols=1)           # Range in every month (scenario)

n = len(xc)
N = range(n)                                    # Nodes, 0 = depot and N[1:] = pickup locations
V = range(K)                                    # Vehicles
M = range(len(R))                               # Months
p = 1 / len(R)                                  # Every month is equally likely
MT = max(due)                                   # Big-M for the time
MC = T100                                       # Big-M for the charging time
MB = max(R) + c.max()                           # Big-M for the battery


# The numbers (1) - (22) are the equation numbers of our formulation of part 3d

model = Model('VRP_charger_nodes')

## Decision variables
x = {}                                          # 1 if vehicle v drives from i to j
for i in N:
    for j in N:
        for v in V:
            x[i,j,v] = model.addVar(vtype=GRB.BINARY)
z = {}                                          # 1 if node i is assigned to vehicle v
for i in N:
    for v in V:
        z[i,v] = model.addVar(vtype=GRB.BINARY)
r = {}                                          # 1 if node i is a charger node of vehicle v
for i in N:
    for v in V:
        r[i,v] = model.addVar(vtype=GRB.BINARY)
u = {}                                          # 1 if vehicle v uses the charger at i in month m
for i in N:
    for v in V:
        for m in M:
            u[i,v,m] = model.addVar(vtype=GRB.BINARY)
s = {}                                          # 1 if month m2 uses at least the chargers of month m
for v in V:
    for m in M:
        for m2 in M:
            if m < m2:
                s[v,m,m2] = model.addVar(vtype=GRB.BINARY)
ts = {}                                         # start of service at node i
tc = {}                                         # charging time at node i
b_in = {}                                       # remaining battery when entering node i
b_out = {}                                      # remaining battery when leaving node i
for var in (ts, tc, b_in, b_out):
    for i in N:
        for v in V:
            for m in M:
                var[i,v,m] = model.addVar(vtype=GRB.CONTINUOUS, lb=0)

## Objective (1): total distance + expected penalty for the time spent on recharging
model.setObjective(quicksum(c[i,j]*x[i,j,v] for i in N for j in N for v in V)
                   + quicksum(p*(P_TC*tc[i,v,m] + P_TU*TU*u[i,v,m]) for i in N for v in V for m in M),
                   GRB.MINIMIZE)

## Constraints
# Routing
for i in N[1:]:
    model.addConstr(quicksum(z[i,v] for v in V) == 1)                                   # (2)
for v in V:
    model.addConstr(quicksum(z[j,v] for j in N[1:]) <= (n-1)*z[0,v])                    # (3)
    for i in N:
        model.addConstr(quicksum(x[i,j,v] for j in N) == z[i,v])                        # (4)
        model.addConstr(quicksum(x[j,i,v] for j in N) == z[i,v])                        # (5)
        model.addConstr(x[i,i,v] == 0)                                                  # (6)

# Time
for v in V:
    for m in M:
        for i in N:
            model.addConstr(ts[i,v,m] >= (ready[0] + c[0,i])*z[i,v])                    # (7)
            model.addConstr(ts[i,v,m] <= due[i]*z[i,v])                                 # (9)
        for i in N[1:]:
            model.addConstr(ts[i,v,m] >= ready[i]*z[i,v])                               # (8)
            for j in N:
                if i != j:
                    model.addConstr(ts[i,v,m] - ts[j,v,m] + tc[i,v,m] + TU*u[i,v,m]
                                    + (service[i] + c[i,j])*x[i,j,v]
                                    <= (MT + MC + TU)*(1 - x[i,j,v]))                   # (10)

# Chargers
model.addConstr(quicksum(r[i,v] for i in N for v in V) <= RN)                           # (11)
for v in V:
    model.addConstr(r[0,v] == 0)                                                        # (13)
    for i in N:
        model.addConstr(r[i,v] <= z[i,v])                                               # (12)
        model.addConstr(r[i,v] <= quicksum(u[i,v,m] for m in M))                        # (15)
        for m in M:
            model.addConstr(u[i,v,m] <= r[i,v])                                         # (14)
            model.addConstr(tc[i,v,m] <= MC*u[i,v,m])                                   # (18)
            for m2 in M:
                if m < m2:
                    model.addConstr(u[i,v,m] - u[i,v,m2] <= 1 - s[v,m,m2])              # (16)
                    model.addConstr(u[i,v,m2] - u[i,v,m] <= s[v,m,m2])                  # (17)

# Battery
for v in V:
    for m in M:
        model.addConstr(b_out[0,v,m] == R[m])                                           # (21)
        for i in N[1:]:
            model.addConstr(b_out[i,v,m] - b_in[i,v,m] == R[m]/T100*tc[i,v,m])          # (19)
            model.addConstr(b_out[i,v,m] <= R[m]*z[i,v])                                # (20)
        for i in N:
            for j in N:
                if i != j:
                    model.addConstr(b_in[j,v,m] - b_out[i,v,m] <= -c[i,j] + MB*(1 - x[i,j,v]))  # (22)

model.update()
model.setParam('OutputFlag', False)
model.Params.timeLimit = 1800
model.optimize()


print('\n' + 78*'=' + '\n' + title + '\n' + 78*'=')
if model.SolCount == 0:
    print('No feasible solution found (%.2f s)' % model.Runtime)
else:
    routes = get_routes(x, n, K)
    distance = sum(c[i,j]*x[i,j,v].X for i in N for j in N for v in V)
    chargers = [(i,v) for v in V for i in routes[v] if r[i,v].X > 0.99]
    print('Total distance      : %.2f' % distance)
    print('Vehicles used       : %d of %d' % (sum(1 for v in V if routes[v]), K))
    print('Charger nodes       : %d of at most %d' % (len(chargers), RN))
    recharges = sum(u[i,v,m].X for i,v in chargers for m in M)
    print('Recharges           : %d in the 12 monthly scenarios' % round(recharges))
    print('Expected penalty    : %.2f' % (model.objVal - distance))
    print('Objective           : %.2f' % model.objVal)
    print('Computational time  : %.2f s (gap %.2f %%)' % (model.Runtime, 100*model.MIPGap))

    print('\nRoutes:')
    for v in V:
        if routes[v]:
            print('  vehicle %d: %7.2f  ' % (v+1, sum(c[i,j]*x[i,j,v].X for i in N for j in N))
                  + ' - '.join(str(i) for i in routes[v]))

    print('\nCharging time per month at every charger node:')
    print('  vehicle  node  ' + ' '.join('%5s' % name[:3] for name in months))
    for i,v in chargers:
        print('  %-7d %5d  ' % (v+1, i) + ' '.join('%5.1f' % tc[i,v,m].X for m in M))

    print('\nBattery level per month when leaving every node (charger node: on arrival and when leaving):')
    for v in V:
        if routes[v]:
            print('  vehicle %d' % (v+1))
            print('  node     ' + ' '.join('%5s' % name[:3] for name in months))
            b = [R[m] for m in M]                   # full battery when leaving the depot
            for k in range(1, len(routes[v])):
                i = routes[v][k]
                b = [b[m] - c[routes[v][k-1],i] for m in M]
                label = 'depot' if i == 0 else str(i)
                if (i,v) in chargers:
                    print('  %-8s ' % (label + ' in') + ' '.join('%5.1f' % (round(b[m], 1) + 0) for m in M))
                    b = [b[m] + R[m]/T100*tc[i,v,m].X for m in M]
                    label = label + ' out'
                print('  %-8s ' % label + ' '.join('%5.1f' % (round(b[m], 1) + 0) for m in M))

    plot_routes(xc, yc, routes, '%s\ntotal distance %.2f' % (title, distance), 'part3d_with_tw.png',
                [i for i,v in chargers])
