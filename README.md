# Black-Scholes PDE Pricer

A finite-difference solver for the Black-Scholes equation, written alongside my BSc in Financial Mathematics at the University of Surrey after the Numerical and Computational Methods and Ordinary Differential Equations modules. It is not coursework. I used an AI assistant to help write the code. I ran it, checked the output against known results and went through it line by line, so I can explain every part.

I wanted to see the numerical analysis happen on a problem I know the answer to. The parameters are K = 100, r = 3%, sigma = 20% and T = 1.

## What I looked at
- **Three schemes for a European call.** Explicit, fully implicit and Crank-Nicolson, checked against the closed-form price of 9.4134. Refining space and time together, the error of the implicit scheme falls with a log-log slope of about -1.40 and Crank-Nicolson with about -1.73. I expected -2 for Crank-Nicolson. It is lower because the payoff has a kink at the strike, which hurts the second-order accuracy.
- **Stability.** The explicit scheme blows up when the time step is too large (on the 100-point grid, with 100 or 200 time steps the values reach 10^71 and above) and settles at the right answer once the step is small enough.
- **American put.** Crank-Nicolson with projected SOR to handle the early-exercise constraint. The value at S = 100 is 6.731, against 6.743 from a 2000-step binomial tree.

## Running it
```
pip install numpy scipy matplotlib
python pde_pricer.py
```
It writes `results.json` and two figures. It takes a few seconds.

## Limits
Constant volatility and a simple grid with no non-uniform spacing, so the error near the strike is larger than it needs to be.
