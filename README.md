# Black-Scholes PDE Pricer

A finite-difference solver for the Black-Scholes equation, written alongside my BSc in Financial Mathematics at the University of Surrey after the Numerical and Computational Methods and Ordinary Differential Equations modules. It is not coursework. I used AI to help write and debug the code, and I checked the outputs against known values.

I wanted to see the numerical analysis happen on a problem I know the answer to. The parameters are K = 100, r = 3%, sigma = 20% and T = 1.

## What I looked at
- **Three schemes for a European call.** Explicit, fully implicit and Crank-Nicolson, checked against the closed-form price of 9.4134. Refining space and time together, the error of the implicit scheme falls with a log-log slope of about -1.40 and Crank-Nicolson with about -1.73. I expected -2 for Crank-Nicolson. It is lower because the payoff has a kink at the strike, which hurts the second-order accuracy.
- **Stability.** On the 100-point grid the explicit scheme is stable only when the time step is below roughly 1/(sigma^2 M^2). With 100 or 200 time steps (2 to 4 times that limit) the values blow up past 10^71. With 400 or more it settles at 9.37, the same accuracy as the other schemes on that grid.
- **American put.** Crank-Nicolson with projected SOR to handle the early-exercise constraint. On a 400 by 400 grid the value at S = 100 is 6.740, against 6.743 from a 2000-step binomial tree.

## Running it
```
pip install -r requirements.txt
python pde_pricer.py
```
It writes `results.json` and the two figures. It takes a few seconds.

## Limits
Constant volatility and a uniform grid, so the error near the strike is larger than it needs to be. A grid that is finer around the strike would be the obvious next step.
