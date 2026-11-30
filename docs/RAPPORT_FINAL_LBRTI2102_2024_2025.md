# LBRTI2102 — Final report: scientific summary and verified comparisons

**Authors:** Adam Malila and Augustin Van Ingelgem — UCLouvain, academic year 2026–2027  
**Report title:** *Beyond a Good Retrospective Fit: Climate-Driven SEIR Modelling of Dengue in Rio de Janeiro, 2024–2025*

This note records the results used in the compiled English Overleaf report (5 A4 pages). The report's figure-rich LaTeX ZIP is delivered separately as a full Overleaf import package.

## Dataset, scope and mechanistic model

The municipality is Rio de Janeiro, Brazil (IBGE 3304557), **not the state**. The project compares January–August 2024 and the same season of 2025, each containing 34 epidemiological weeks.

Population: 6,729,894 (2024). The SEIR human state is S, E, I, R with a cumulative counter C for E→I events. Conservation is S+E+I+R=N. Expected reports in week k are rho times the difference in C between weekly boundaries. The mosquitoes are represented *implicitly* by beta(t), not by vector compartments.

The baseline beta is constant. Climate models relate beta(t) to standardized temperature, humidity and/or their interaction. SciPy RK45 solves each week separately. Baseline biological scenario assumptions are sigma=gamma=0.2 per day, rho=0.40, S0/N=0.20. None is claimed to be independently identified for Rio.

2024: **115,634 probable cases** over 34 weeks, peak **15,067** (week of 18 February).  
2025: **9,333 probable cases** over 34 weeks, peak **628** (week of 9 February).

## Why a good 2024 fit was misleading

The original 2024 weather experiment improved the *last 12 weeks* RMSE from **1,337.3** (constant SEIR) to **331.7** cases/week, but shifted the simulated peak **five weeks late**. Its rainfall variable came from an unverified legacy approximation and cannot support causal rainfall conclusions.

An exploratory 2024 temperature×relative-humidity interaction (lag 4 weeks) attained **132.9** cases/week internal chronological RMSE, but transferred catastrophically to 2025: **RMSE 64,376.4**, maximum simulated **346,005 cases/week**, and effective beta reaching **61.3 day⁻¹**.

The constant-transmission SEIR had a 2025 RMSE of **263.7** but predicted its peak **28 weeks too late**.

## Literature-inspired post-hoc diagnostics

A phenomenological bounded thermal response G(T)=exp[-(T−28)²/(2×6²)] was tested alongside bounded relative humidity. **28°C and width 6°C are scenario inputs**, not parameters estimated from Rio. Model families were tried *after* examining 2025, making their 2025 scores **post-hoc comparisons**, not independent prospective validations.

| Conditional 2025 model | RMSE (cases/week) | MAE | Peak lag (weeks) | Total cases error |
| --- | ---: | ---: | ---: | ---: |
| Older unbounded temperature×humidity | 64,376.4 | 16,292.2 | +5 | +5,823.4% |
| Constant SEIR | 263.7 | 217.5 | +28 | +65.2% |
| Humidity-only SEIR | 198.0 | 154.9 | −4 | −52.3% |
| Unimodal temperature + bounded humidity | **106.0** | **80.4** | **−1** | **−24.8%** |
| Unimodal T + bounded T×RH interaction | 129.6 | 97.2 | −1 | −31.1% |

2025 scores cover **33 weeks**: the first 2025 observed week seeds the E and I compartments and is excluded from scoring. The best bounded candidate estimated approximately **6,838** reported cases against **9,088** observed across those 33 weeks (−24.8% total error) and its peak height was underestimated by approximately 34.8%. Its **2024 internal RMSE (453.0)** was worse than the earlier unbounded interaction (132.9).

Additional diagnostics include **15 combinations** of initial susceptibility S0/N and reporting fraction rho, plus three illustrative (not measured) reporting-delay distributions. They demonstrate sensitivity but do not identify the true susceptibility, serotype distribution or actual notification lag. Simple delay shifting did not fix the constant model's peak.

## Important limits

- These models use **retrospectively observed 2025 weather**; there is no issued 2024→2025 prospective forecast.
- Susceptibility, reporting fraction, climate response, mosquito dynamics and serotypes are not all identifiable from a single notified case series.
- Corrected precipitation must be obtained from the Mosqlimate API (precip_fixed=true), not inferred by multiplying the old precip_med variable.
- The model choice was informed by analysis of 2025, making a **fresh, pre-specified independent period** essential before predictive claims.
- The one-step persistence benchmark uses a different evaluation horizon and is not directly ranked against season-long SEIR transfer.

## Source and literature pointers

Student pipeline: [rio_dengue_analysis.py](../rio_dengue_analysis.py) and [Dengue_Rio.ipynb](../notebooks/Dengue_Rio.ipynb). The audit figures and scenario tables are produced from the student's `ANALYSE_2024_2025.zip`.

- Hanert, LBRTI2102 course handouts, Lectures 3–5.
- Alves et al. (2021), https://doi.org/10.3390/ijerph18189493
- Xavier et al. (2021), https://doi.org/10.1371/journal.pone.0251403
- Mordecai et al. (2017), https://doi.org/10.1371/journal.pntd.0005568
- Bergström et al. (2026), https://doi.org/10.1007/s11538-026-01656-w
- Bastos et al. (2019), https://doi.org/10.1002/sim.8303
- Mosqlimate Climate Weekly API, https://api.mosqlimate.org/docs/datastore/GET/climate-weekly/

**Evidence status:** descriptive figures and conditional results are verified from the supplied data; claims of independent predictive skill are not supported.