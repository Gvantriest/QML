# ME44207 Quantitative Methods for Logistics - Group Assignment Q2
# Group 2: <names of the group members>
# Part 3b and 3c - two-stage stochastic model with emergency charging
from common import *


# Model of part 3a, the numbers (1) - (16) are the equation numbers of our formulation
#   K = number of vehicles, P = penalty per emergency recharge, tw = with time windows
def solve_emergency(filename, K, P, tw, title, plotname):
    xc, yc, ready, due, service, c = read_data(filename)
    months = np.loadtxt(RANGE_FILE, usecols=0, dtype=str)
    R = np.loadtxt(RANGE_FILE, usecols=1)       # Range in every month (scenario)

    n = len(xc)
    N = range(n)                                # Nodes, 0 = depot and N[1:] = pickup locations
    V = range(K)                                # Vehicles
    M = range(len(R))                           # Months
    p = 1 / len(R)                              # Every month is equally likely
    MN = n                                      # Big-M for the visit order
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
    u = {}                                      # visit order (without time windows)
    t = {}                                      # start of service (with time windows)
    for i in N:
        for v in V:
            if tw:
                t[i,v] = model.addVar(vtype=GRB.CONTINUOUS, lb=0)
            else:
                u[i,v] = model.addVar(vtype=GRB.CONTINUOUS, lb=0)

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

    for v in V:
        if not tw:                              # Subtour elimination
            model.addConstr(u[0,v] == z[0,v])                                           # (9)
            for i in N[1:]:
                model.addConstr(u[i,v] <= MN*z[i,v])                                    # (10)
                model.addConstr(quicksum(z[j,v] for j in N) - u[i,v] >= 0)              # (11)
                model.addConstr(u[i,v] >= 2*z[i,v])                                     # (12)
                for j in N[1:]:
                    if i != j:
                        model.addConstr(u[i,v] - u[j,v] + (MN+1)*x[i,j,v] <= MN)        # (8)
        else:                                   # Time
            for i in N:
                model.addConstr(t[i,v] >= (ready[0] + c[0,i])*z[i,v])                   # (13)
                model.addConstr(t[i,v] <= due[i]*z[i,v])                                # (15)
            for i in N[1:]:
                model.addConstr(t[i,v] >= ready[i]*z[i,v])                              # (14)
                for j in N:
                    if i != j:
                        model.addConstr(t[i,v] - t[j,v] + (MT + service[i] + c[i,j])*x[i,j,v] <= MT)  # (16)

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
    recharges = sum(r[v,m].X for v in V for m in M)
    print('Total distance      : %.2f' % distance)
    print('Vehicles used       : %d of %d' % (sum(1 for v in V if routes[v]), K))
    print('Emergency recharges : %d in the 12 monthly scenarios' % round(recharges))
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
