# ME44207 Quantitative Methods for Logistics - Group Assignment Q2
# Group 2: Lykaios Delemarre, Hester Storm, Gideon van Triest, Savino Every
# Part 3d - our own recourse strategy: recharging at charger nodes
# Large instance, 5 vehicles, with time windows
from common import *

P_TC = 1                                        # Penalty per unit of charging time
P_TU = 1                                        # Penalty per unit of fixed time at a charger
T100 = 60                                       # Time to charge a vehicle from empty to full
TU = 10                                         # Fixed time to start and end the use of a charger
RN = 3                                          # Maximum number of charger nodes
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

    plot_routes(xc, yc, routes, '%s\ntotal distance %.2f' % (title, distance), 'part3d_with_tw.png',
                [i for i,v in chargers])
