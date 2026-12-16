# Newton Solver

This solver iteratively converges towards a local solution of the equation $f(x) = 0$, via the following formula:

$$x_{k+1} = x_k - f'(x_k)^{-1} f(x_k)$$

In a Cartesian context, the right hand side of this formula calculates the x-intercept $x_{k+1}$ of a line with slope $f'(x_k),$ which intersects point $x_k$. It returns the x-coordinate of said intercept. In our situation, the function returns the vector $x$ that solves:

$$f(x) = 0, x \in \mathbb{R}^n$$

The function accepts the following inputs:

- ```func```: A ```NonLinearFunction```, representing the function that is to be solved.

- ```x```: A vector, representing the result of the above equation. This will contain the result after execution.

- ```tol```: Solution error tolerance, indicating the threshold at which the answer is considered sufficiently accurate, and calculation is stopped.

- ```maxsteps```: The maximum number of iteration steps. Should this be exceeded, the solution is considered to not converge, and calculation is stopped.
