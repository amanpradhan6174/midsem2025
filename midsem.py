# midsem.py
# Name - Aman Pradhan
# roll Number - 2311020
import math
from mylib import LCG, NewtonRaphsonMethod, LUDecomposition, GaussSeidelSolver

#Problem 1: Area of Ellipse
def q1_ellipse_area():
    a, b = 2.0, 1.0  # semi-major, semi-minor axes
    analytical = math.pi * a * b

    
    lcg = LCG(seed=123)
    n = 0
    inside = 0
    # Loop until within 5% of analytical value
    while True:
        n += 1
        x = (lcg.uniform() * 2 * a) - a
        y = (lcg.uniform() * 2 * b) - b
        if (x / a)**2 + (y / b)**2 <= 1:
            inside += 1
        if n % 1000 == 0:
            area = (inside / n) * (4 * a * b)
            if abs(area - analytical) / analytical < 0.05:
                break
    return area, n

# Problem 2: Wein's Law
def q2_wein_law():
    f = lambda x: (x - 5) * math.exp(x) + 5
    df = lambda x: math.exp(x) * (x - 4)
    newton = NewtonRaphsonMethod(f, df, tol=1e-6, max_iter=100)
    x_root = newton.solve(4.9)  # initial guess

    # Ensure x_root is a float
    if isinstance(x_root, (list, tuple)):
        x_root = x_root[0]

    # Wein's constant b
    h = 6.626e-34
    c = 3e8
    k = 1.381e-23
    b_constant = (h * c) / (k * x_root)
    return x_root, b_constant

# Problem 3: Matrix Inverse
def q3_matrix_inverse():
    # Read matrix from file
    matrix_file = "matrixlu.txt"
    with open(matrix_file, "r") as f:
        lines = f.readlines()
    # Convert lines to a numeric 2D list
    A = [list(map(float, line.split())) for line in lines if line.strip()]
    
    # Create LUDecomposition object
    lu = LUDecomposition(A)
    
    # Compute inverse using LUDecomposition's inverse method
    inv_A = lu.inverse()
    
    # Round each element to 3 decimals
    inv_A_rounded = [[round(num, 3) for num in row] for row in inv_A]
    
    return inv_A_rounded

#Problem 4: Gauss-Seidel Solver
def q4_gauss_seidel():
    # Read matrix A and vector B from file
    A_file = "matrixa.txt"
    B_file = "vectorb.txt"
    with open(A_file, "r") as f:
        A = [list(map(float, line.split())) for line in f.readlines() if line.strip()]
    with open(B_file, "r") as f:
        b = [float(line.strip()) for line in f.readlines() if line.strip()]

    gs = GaussSeidelSolver(A, b, tol=1e-6, max_iter=1000)
    x = gs.solve()
    return x

#   results are written in  output.txt
with open("output.txt", "w", encoding="utf-8") as f:
    # Problem 1
    area, points = q1_ellipse_area()
    f.write(f"Problem 1: Area of Ellipse ≈ {area} (points used: {points})\n\n")

    # Problem 2
    x_root, b_constant = q2_wein_law()
    f.write(f"Problem 2: Root x ≈ {x_root}\n")
    f.write(f"         Wein's constant b ≈ {b_constant} m·K\n\n")

    # Problem 3
    inv_matrix = q3_matrix_inverse()
    f.write("Problem 3: Inverse of the matrix (rounded to 3 decimals):\n")
    for row in inv_matrix:
        f.write("  " + " ".join(f"{num:.3f}" for num in row) + "\n")
    f.write("\n")

    # Problem 4
    gs_solution = q4_gauss_seidel()
    f.write("Problem 4: Solution of Ax = b using Gauss-Seidel:\n")
    for xi in gs_solution:
        f.write(f"{xi:.6f}\n")
