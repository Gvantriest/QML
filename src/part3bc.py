"""
Part 3b and 3c - two-stage stochastic model with emergency charging

The model follows our formulation "Assignment 3a QML"; the numbers in the comments are the
equation numbers of that document.

Run from the repository root:
  python src/part3bc.py        (3b and 3c)
  python src/part3bc.py 3b     (only 3b)
  python src/part3bc.py 3c     (only 3c)
"""
import sys

import gurobipy as gp
from gurobipy import GRB

import common

PENALTIES = [10, 60, 200]     # penalty per emergency recharge
N_VEHICLES_LARGE = 5          # number of vehicles for the large instance (part 3c)


def build_model(locations, month_ranges, n_vehicles, penalty, time_windows):
    """Returns the model, the routes x and the recharges r[v, m]."""
    N = list(range(len(locations)))          # nodes, 0 = depot
    customers = N[1:]
    V = list(range(n_vehicles))
    months = list(range(len(month_ranges)))
    p = 1.0 / len(months)                     # every month is equally likely

    C = common.distance_matrix(locations)
    T_r = locations["READYTIME"].to_numpy(dtype=float)
    T_d = locations["DUETIME"].to_numpy(dtype=float)
    T_s = locations["SERVICETIME"].to_numpy(dtype=float)
    M_N = len(N)
    M_T = T_d.max()

    model = gp.Model("VRP_emergency_charging")
    x = model.addVars(N, N, V, vtype=GRB.BINARY, name="x")
    z = model.addVars(N, V, vtype=GRB.BINARY, name="z")
    r = model.addVars(V, months, vtype=GRB.INTEGER, lb=0, name="r")

    # (1) total distance + expected penalty
    model.setObjective(
        gp.quicksum(C[i, j] * x[i, j, v] for i in N for j in N for v in V)
        + gp.quicksum(p * penalty * r[v, m] for v in V for m in months), GRB.MINIMIZE)

    for i in customers:
        model.addConstr(gp.quicksum(z[i, v] for v in V) == 1)                          # (2)
    for v in V:
        model.addConstr(gp.quicksum(z[j, v] for j in customers) <= (M_N - 1) * z[0, v])  # (3)
        for i in N:
            model.addConstr(gp.quicksum(x[i, j, v] for j in N) == z[i, v])             # (4)
            model.addConstr(gp.quicksum(x[j, i, v] for j in N) == z[i, v])             # (5)
            model.addConstr(x[i, i, v] == 0)                                           # (7)
        route_length = gp.quicksum(C[i, j] * x[i, j, v] for i in N for j in N)
        for m in months:
            model.addConstr(r[v, m] >= route_length / month_ranges[m] - 1)             # (6)

    if not time_windows:
        # subtour elimination (8)-(12)
        u = model.addVars(N, V, lb=0.0, name="u")
        for v in V:
            model.addConstr(u[0, v] == z[0, v])                                        # (9)
            for i in customers:
                model.addConstr(u[i, v] <= M_N * z[i, v])                              # (10)
                model.addConstr(gp.quicksum(z[j, v] for j in N) - u[i, v] >= 0)        # (11)
                model.addConstr(u[i, v] >= 2 * z[i, v])                                # (12)
                for j in customers:
                    if i != j:
                        model.addConstr(u[i, v] - u[j, v] + (M_N + 1) * x[i, j, v] <= M_N)  # (8)
    else:
        # time constraints (13)-(16)
        t = model.addVars(N, V, lb=0.0, name="t")
        for v in V:
            for i in N:
                model.addConstr(t[i, v] >= (T_r[0] + C[0, i]) * z[i, v])               # (13)
                model.addConstr(t[i, v] <= T_d[i] * z[i, v])                           # (15)
            for i in customers:
                model.addConstr(t[i, v] >= T_r[i] * z[i, v])                           # (14)
                for j in N:
                    if i != j:
                        model.addConstr(
                            t[i, v] - t[j, v] + (M_T + T_s[i] + C[i, j]) * x[i, j, v] <= M_T)  # (16)

    model.Params.TimeLimit = common.TIME_LIMIT
    model.Params.OutputFlag = 0
    return model, x, r


def solve_and_report(locations, ranges, n_vehicles, penalty, time_windows, title, filename):
    """Solve one experiment, print the results and save the plot."""
    month_names = [name[:3] for name in ranges["MONTH"]]
    month_ranges = ranges["RANGE"].to_numpy(dtype=float)
    C = common.distance_matrix(locations)

    model, x, r = build_model(locations, month_ranges, n_vehicles, penalty, time_windows)
    model.optimize()

    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)
    if model.SolCount == 0:
        print(f"No solution found ({model.Runtime:.2f} s)")
        return

    routes = common.extract_routes(x, len(locations), n_vehicles)
    total_distance = sum(C[i, j] for route in routes.values()
                         for i, j in zip(route[:-1], route[1:]))
    total_recharges = sum(round(r[v, m].X) for v in routes for m in range(len(month_ranges)))
    expected_penalty = penalty * total_recharges / len(month_ranges)
    used = sum(1 for route in routes.values() if route)

    print(f"Total distance      : {total_distance:.2f}")
    print(f"Vehicles used       : {used} of {n_vehicles}")
    print(f"Emergency recharges : {total_recharges} in the 12 monthly scenarios")
    print(f"Expected penalty    : {expected_penalty:.2f}")
    print(f"Objective           : {model.ObjVal:.2f}")
    print(f"Computational time  : {model.Runtime:.2f} s (gap {100 * model.MIPGap:.2f} %)")

    print("\nRoutes and recharges per month:")
    print(f"  {'vehicle':<8}{'distance':>9}  " + " ".join(month_names) + "  route")
    for v, route in routes.items():
        if route:
            length = sum(C[i, j] for i, j in zip(route[:-1], route[1:]))
            recharges = " ".join(f"{round(r[v, m].X):>3}" for m in range(len(month_ranges)))
            print(f"  {v + 1:<8}{length:>9.2f}  {recharges}  " + " - ".join(map(str, route)))

    common.plot_routes(locations, routes, f"{title}\ntotal distance {total_distance:.2f}",
                       filename)


def run_3b():
    locations = common.read_locations(common.GEO_FILE)
    ranges = common.read_ranges(common.RANGE_FILE)
    for time_windows in (True, False):
        case = "with" if time_windows else "without"
        for penalty in PENALTIES:
            solve_and_report(locations, ranges, common.N_VEHICLES, penalty, time_windows,
                             f"Part 3b - penalty = {penalty}, {case} time windows",
                             f"part3b_P{penalty}_{case}_tw.png")


def run_3c():
    locations = common.read_locations(common.GEO_FILE_LARGE)
    ranges = common.read_ranges(common.RANGE_FILE)
    for penalty in PENALTIES:
        solve_and_report(locations, ranges, N_VEHICLES_LARGE, penalty, True,
                         f"Part 3c - penalty = {penalty}, large instance, with time windows",
                         f"part3c_P{penalty}_with_tw.png")


if __name__ == "__main__":
    parts = sys.argv[1:]
    if not parts or "3b" in parts:
        run_3b()
    if not parts or "3c" in parts:
        run_3c()
