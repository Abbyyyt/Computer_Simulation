# N-body Solar System and Kepler's Laws

This project simulates the Sun, Mercury, Venus, Earth, Mars, and Jupiter under mutual Newtonian gravity. It updates velocities and positions with the symplectic Euler method, allowing the Sun to move as the planets exert forces on it.

The simulated orbits are analyzed in a Sun-centered frame. The code fits orbital ellipses, measures how constant the swept area per unit time is, and compares orbital periods with the $P^2 \propto a^3$ relation. These checks show how Kepler's laws emerge approximately from the N-body simulation.

**Run:** Open this folder in MATLAB and execute `solar_system_final.m`. See the [report](report.pdf) for the method and results.
