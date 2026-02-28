#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>

using namespace std;

const double EPSILON = 1e-9;

void printMatrix(const vector<vector<double>>& matrix, int n) {
    cout << fixed << setprecision(4);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j <= n; j++) {
            cout << setw(12) << matrix[i][j];
        }
        cout << endl;
    }
    cout << "----------------------------------------------" << endl;
}

int gaussElimination(vector<vector<double>>& matrix, int n, vector<double>& solution) {
    // Forward Elimination with Partial Pivoting
    for (int col = 0; col < n; col++) {
        // Step 1: Find the pivot row (row with largest absolute value in current column)
        int pivotRow = col;
        double maxVal = abs(matrix[col][col]);
        for (int row = col + 1; row < n; row++) {
            if (abs(matrix[row][col]) > maxVal) {
                maxVal = abs(matrix[row][col]);
                pivotRow = row;
            }
        }

        // Check for zero pivot (singular matrix)
        if (abs(matrix[pivotRow][col]) < EPSILON) {
            cout << "Error: Matrix is singular or nearly singular. No unique solution exists." << endl;
            return -1;
        }

        // Step 2: Swap current row with pivot row
        if (pivotRow != col) {
            swap(matrix[col], matrix[pivotRow]);
            cout << "Swapped Row " << col + 1 << " with Row " << pivotRow + 1 << endl;
        }

        // Step 3: Eliminate all entries below the pivot
        for (int row = col + 1; row < n; row++) {
            double factor = matrix[row][col] / matrix[col][col];
            for (int j = col; j <= n; j++) {
                matrix[row][j] -= factor * matrix[col][j];
            }
            cout << "R" << row + 1 << " = R" << row + 1 << " - (" << fixed << setprecision(4) << factor << ") * R" << col + 1 << endl;
        }

        cout << "\nMatrix after eliminating column " << col + 1 << ":" << endl;
        printMatrix(matrix, n);
    }

    // Back Substitution
    solution.resize(n);
    for (int i = n - 1; i >= 0; i--) {
        solution[i] = matrix[i][n];
        for (int j = i + 1; j < n; j++) {
            solution[i] -= matrix[i][j] * solution[j];
        }
        solution[i] /= matrix[i][i];
    }

    return 0;
}

int main() {
    int n;
    cout << "========================================" << endl;
    cout << "     Gauss Elimination Method Solver    " << endl;
    cout << "========================================" << endl;
    cout << "\nEnter the number of equations (n): ";
    cin >> n;

    // Augmented matrix [A | b] of size n x (n+1)
    vector<vector<double>> matrix(n, vector<double>(n + 1));

    cout << "\nEnter the augmented matrix [A | b] row by row:" << endl;
    cout << "(Each row should have " << n + 1 << " values: n coefficients + 1 constant)" << endl;
    for (int i = 0; i < n; i++) {
        cout << "Row " << i + 1 << ": ";
        for (int j = 0; j <= n; j++) {
            cin >> matrix[i][j];
        }
    }

    cout << "\n--- Initial Augmented Matrix ---" << endl;
    printMatrix(matrix, n);

    cout << "\n=== Forward Elimination Phase ===" << endl;
    vector<double> solution;
    int result = gaussElimination(matrix, n, solution);

    if (result == 0) {
        cout << "\n=== Solution ===" << endl;
        cout << fixed << setprecision(6);
        for (int i = 0; i < n; i++) {
            cout << "x" << i + 1 << " = " << solution[i] << endl;
        }
    }

    return 0;
}
