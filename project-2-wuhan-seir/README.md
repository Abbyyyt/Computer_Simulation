# Three-phase SEIR Model of Wuhan's First COVID-19 Wave

This project models the first Wuhan outbreak with susceptible, exposed, infectious, and removed populations. The transmission rate changes across three phases to represent changing epidemic conditions. A three-phase SIR model provides a comparison.

Before fitting, the code redistributes the February 2020 reporting spike over seven days. It then uses MATLAB's ODE solver and parameter optimization to fit cumulative and daily case trajectories. The report also examines sensitivity to latent and infectious periods and an extension in which exposed people can transmit partially.

**Run:** Open this folder in MATLAB and execute `fit_three_phase_seir_covid_wuhan.m` using `wuhan_first_wave_template.csv`. Execute `fit_three_phase_seir_teacher_extensions1.m` for the analyses in Section 9. See the [report](report.pdf) for results.
