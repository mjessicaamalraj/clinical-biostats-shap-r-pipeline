Clinical Biostatistics & Explainable ML Pipeline (Python + R + DuckDB + SHAP)

End-to-end biostatistics, explainable cheminformatics, and in-memory analytical SQL workflow demonstrating four core R&D methodologies:

#	Skill	Tooling	Dataset	Key Outputs
1
	Survival Analysis	lifelines (Kaplan-Meier, Log-Rank, Cox Proportional Hazards)	Seeded 500-patient synthetic oncology cohort (known ground-truth HRs)	km_by_stage.png, km_by_arm.png, cox_forest_plot.png

2
	Explainable AI (XAI)	LightGBM + SHAP + RDKit	MoleculeNet BBBP (2,050 compounds)	shap_summary.png, shap_beeswarm.png

3
	Analytical SQL	DuckDB (in-memory window functions RANK() OVER)	Clinical cohort + BBBP descriptors	Ranked risk-tier & CNS MPO tables

4
	R Biostatistics Cross-Check	R (survival, survminer)	Same cohort CSV	survival_analysis.R

Methodology & Data Transparency: Section 1 generates a seeded, reproducible 500-patient oncology survival cohort with known ground-truth hazard ratios (HR) to verify statistical recovery (Kaplan-Meier log-rank tests and multivariable CoxPH confidence intervals), while Section 2 evaluates real molecular structures from MoleculeNet BBBP.

Clinical Biostatistics & Explainable ML Pipeline (Python + R + DuckDB + SHAP)Export to Sheets
