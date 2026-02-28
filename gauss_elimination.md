# Gauss Elimination Method

## What is Gauss Elimination?

Gauss Elimination is a systematic method for solving systems of linear equations. It transforms a system of equations into an **upper triangular matrix** using elementary row operations, and then solves for the unknowns using **back substitution**.

---

## The Idea

Given a system of `n` linear equations with `n` unknowns:

$$
\begin{cases}
a_{11}x_1 + a_{12}x_2 + \cdots + a_{1n}x_n = b_1 \\
a_{21}x_1 + a_{22}x_2 + \cdots + a_{2n}x_n = b_2 \\
\vdots \\
a_{n1}x_1 + a_{n2}x_2 + \cdots + a_{nn}x_n = b_n
\end{cases}
$$

We represent this as an **augmented matrix** $[A \mid b]$:

$$
\left[\begin{array}{cccc|c}
a_{11} & a_{12} & \cdots & a_{1n} & b_1 \\
a_{21} & a_{22} & \cdots & a_{2n} & b_2 \\
\vdots & \vdots & \ddots & \vdots & \vdots \\
a_{n1} & a_{n2} & \cdots & a_{nn} & b_n
\end{array}\right]
$$

---

## Two Main Phases

### Phase 1: Forward Elimination

Convert the matrix to **upper triangular form** by eliminating entries below the diagonal. For each column `k`, we eliminate all entries below the pivot `a[k][k]` by subtracting a suitable multiple of row `k` from each row below it.

**With Partial Pivoting:** Before eliminating, we swap the current row with the row that has the **largest absolute value** in the current column. This improves numerical stability and avoids division by zero.

$$
\text{factor} = \frac{a_{ik}}{a_{kk}}, \quad R_i \leftarrow R_i - \text{factor} \times R_k
$$

After forward elimination, the matrix looks like:

$$
\left[\begin{array}{cccc|c}
a'_{11} & a'_{12} & \cdots & a'_{1n} & b'_1 \\
0 & a'_{22} & \cdots & a'_{2n} & b'_2 \\
\vdots & \vdots & \ddots & \vdots & \vdots \\
0 & 0 & \cdots & a'_{nn} & b'_n
\end{array}\right]
$$

### Phase 2: Back Substitution

Starting from the last equation and working upward:

$$
x_n = \frac{b'_n}{a'_{nn}}
$$

$$
x_i = \frac{b'_i - \sum_{j=i+1}^{n} a'_{ij} x_j}{a'_{ii}}, \quad i = n-1, n-2, \ldots, 1
$$

---

## Worked Example

Solve the system:

$$
\begin{cases}
2x + y - z = 8 \\
-3x - y + 2z = -11 \\
-2x + y + 2z = -3
\end{cases}
$$

**Augmented Matrix:**

$$
\left[\begin{array}{ccc|c}
2 & 1 & -1 & 8 \\
-3 & -1 & 2 & -11 \\
-2 & 1 & 2 & -3
\end{array}\right]
$$

**Step 1:** Eliminate column 1 below pivot:
- $R_2 = R_2 - (-1.5) \times R_1$
- $R_3 = R_3 - (-1) \times R_1$

**Step 2:** Eliminate column 2 below pivot.

**Back Substitution** gives: $x_1 = 2, \; x_2 = 3, \; x_3 = -1$

---

## Time Complexity

| Phase                | Complexity   |
|----------------------|-------------|
| Forward Elimination  | $O(n^3)$    |
| Back Substitution    | $O(n^2)$    |
| **Total**            | $O(n^3)$    |

---

## Line-by-Line Code Explanation

### Headers and Constants

```cpp
#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>
```
- `<iostream>` — for input/output (`cin`, `cout`).
- `<vector>` — for dynamic 2D arrays to store the matrix.
- `<cmath>` — for `abs()` (absolute value), used in pivoting.
- `<iomanip>` — for `setw()` and `setprecision()` to format output neatly.

```cpp
using namespace std;
```
- Allows using standard library names without the `std::` prefix.

```cpp
const double EPSILON = 1e-9;
```
- A very small threshold to detect near-zero values. If a pivot is smaller than this, we treat the matrix as singular (no unique solution).

---

### `printMatrix` Function

```cpp
void printMatrix(const vector<vector<double>>& matrix, int n) {
```
- Takes the augmented matrix (by const reference to avoid copying) and the number of equations `n`.

```cpp
    cout << fixed << setprecision(4);
```
- Sets output to fixed-point notation with 4 decimal places.

```cpp
    for (int i = 0; i < n; i++) {
        for (int j = 0; j <= n; j++) {
            cout << setw(12) << matrix[i][j];
        }
        cout << endl;
    }
```
- Iterates over each row (`i`) and each column (`j`, from 0 to `n` inclusive since the last column is the constant `b`).
- `setw(12)` ensures each number is printed in a field 12 characters wide for aligned output.

```cpp
    cout << "----------------------------------------------" << endl;
```
- Prints a separator line after the matrix.

---

### `gaussElimination` Function

```cpp
int gaussElimination(vector<vector<double>>& matrix, int n, vector<double>& solution) {
```
- Takes the augmented matrix (by reference — it will be modified in place), the size `n`, and a reference to the solution vector.
- Returns `0` on success, `-1` if the matrix is singular.

#### Forward Elimination Loop

```cpp
    for (int col = 0; col < n; col++) {
```
- Outer loop over each column (each variable to eliminate). `col` is the current pivot column.

##### Step 1: Find the Pivot Row (Partial Pivoting)

```cpp
        int pivotRow = col;
        double maxVal = abs(matrix[col][col]);
```
- Start by assuming the pivot is in the current row (`col`). Record its absolute value.

```cpp
        for (int row = col + 1; row < n; row++) {
            if (abs(matrix[row][col]) > maxVal) {
                maxVal = abs(matrix[row][col]);
                pivotRow = row;
            }
        }
```
- Search all rows below for a larger absolute value in the current column. Track which row has the maximum.

##### Singularity Check

```cpp
        if (abs(matrix[pivotRow][col]) < EPSILON) {
            cout << "Error: Matrix is singular or nearly singular. No unique solution exists." << endl;
            return -1;
        }
```
- If the best pivot we found is essentially zero, the system has no unique solution. Return an error.

##### Step 2: Swap Rows

```cpp
        if (pivotRow != col) {
            swap(matrix[col], matrix[pivotRow]);
            cout << "Swapped Row " << col + 1 << " with Row " << pivotRow + 1 << endl;
        }
```
- If the best pivot is not already in the current row, swap the two rows. `swap()` on vectors is O(1) — it just swaps internal pointers.

##### Step 3: Eliminate Below the Pivot

```cpp
        for (int row = col + 1; row < n; row++) {
```
- For every row below the pivot row:

```cpp
            double factor = matrix[row][col] / matrix[col][col];
```
- Compute the elimination factor: $\text{factor} = \frac{a[\text{row}][\text{col}]}{a[\text{col}][\text{col}]}$

```cpp
            for (int j = col; j <= n; j++) {
                matrix[row][j] -= factor * matrix[col][j];
            }
```
- Subtract `factor * pivot_row` from the current row, element by element. This zeroes out the entry at `[row][col]` and updates the rest of the row including the constant column.

```cpp
            cout << "R" << row + 1 << " = R" << row + 1 << " - (" << fixed << setprecision(4) << factor << ") * R" << col + 1 << endl;
```
- Print the row operation performed for educational clarity.

```cpp
        cout << "\nMatrix after eliminating column " << col + 1 << ":" << endl;
        printMatrix(matrix, n);
```
- Show the matrix state after each elimination step.

#### Back Substitution

```cpp
    solution.resize(n);
```
- Allocate space for the `n` unknowns.

```cpp
    for (int i = n - 1; i >= 0; i--) {
```
- Start from the last equation and work upward.

```cpp
        solution[i] = matrix[i][n];
```
- Start with the constant term $b'_i$ (the rightmost column).

```cpp
        for (int j = i + 1; j < n; j++) {
            solution[i] -= matrix[i][j] * solution[j];
        }
```
- Subtract all already-known terms: $a'_{ij} \times x_j$ for $j > i$.

```cpp
        solution[i] /= matrix[i][i];
```
- Divide by the diagonal coefficient to isolate $x_i$.

```cpp
    return 0;
```
- Signal success.

---

### `main` Function

```cpp
    int n;
    cout << "Enter the number of equations (n): ";
    cin >> n;
```
- Read the number of equations from the user.

```cpp
    vector<vector<double>> matrix(n, vector<double>(n + 1));
```
- Create an `n × (n+1)` augmented matrix initialized to zero.

```cpp
    for (int i = 0; i < n; i++) {
        cout << "Row " << i + 1 << ": ";
        for (int j = 0; j <= n; j++) {
            cin >> matrix[i][j];
        }
    }
```
- Read each row of the augmented matrix from the user. Each row has `n` coefficients + 1 constant.

```cpp
    printMatrix(matrix, n);
```
- Display the initial matrix.

```cpp
    vector<double> solution;
    int result = gaussElimination(matrix, n, solution);
```
- Call the Gauss elimination function.

```cpp
    if (result == 0) {
        for (int i = 0; i < n; i++) {
            cout << "x" << i + 1 << " = " << solution[i] << endl;
        }
    }
```
- If successful, print each variable's value.

---

## How to Compile and Run

```bash
g++ -o gauss_elimination gauss_elimination.cpp
./gauss_elimination
```

### Sample Input

```
3
2 1 -1 8
-3 -1 2 -11
-2 1 2 -3
```

### Expected Output

```
x1 = 2.000000
x2 = 3.000000
x3 = -1.000000
```
