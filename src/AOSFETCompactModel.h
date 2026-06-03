/*******************************************************************************
* Copyright (c) 2025
* Georgia Institute of Technology
*
* This source code is part of NeuroSim (NS)-Cache - a framework developed for early
* exploration of cache memories in advanced technology nodes (FinFET, nanosheet, CFET generations).
* The tool extends previously developed Destiny, NVSim, and Cacti3dd. (Copyright Information Below)
* Copyright of the model is maintained by the developers, and the model is distributed under
* the terms of the Creative Commons Attribution-NonCommercial 4.0 International Public License (see LICENSE)
*
* This AOS FET compact model is based on work by Jay Sonawane.
*******************************************************************************/

#ifndef AOSFETCOMPACTMODEL_H_
#define AOSFETCOMPACTMODEL_H_

class AOSFETCompactModel {
public:
	struct Parameters {
		double q;                 /* Elementary charge, Unit: C */
		double k;                 /* Boltzmann constant, Unit: J/K */
		double temperature;       /* Operating temperature, Unit: K */
		double tailTemperature;   /* Characteristic temperature for DOS tail states, Unit: K */
		double eps0;              /* Vacuum permittivity, Unit: F/m */
		double semiconductorPermittivity;
		double nu0T0;             /* Band conduction effective density parameter */
		double flatBandVoltage;   /* Flat-band voltage, Unit: V */
		double width;             /* Channel width, Unit: m */
		double length;            /* Channel length, Unit: m */
		double trapDensity;       /* Trap density from compact-model calibration */
		double fermiReference;    /* Fermi level reference */
		double oxideCapacitance;  /* Oxide capacitance per unit area, Unit: F/m^2 */
		double overlapCapacitance;/* Gate overlap capacitance, Unit: F */

		double vrhThreshold;      /* VRH mobility threshold, Unit: V */
		double percolationThreshold; /* Percolation mobility threshold, Unit: V */
		double vrhPrefactor;      /* VRH mobility prefactor, Unit: cm^2/Vs */
		double percolationPrefactor; /* Percolation mobility prefactor, Unit: cm^2/Vs */
		double percolationExponent;
		bool useConstantMobility; /* If true, use mobility instead of the compact mobility model */
		double mobility;          /* Constant mobility override, Unit: m^2/Vs */

		double leakageSwingFactor;
		double leakageSurfacePotentialReference;
		double currentFloor;      /* Minimum leakage current, Unit: A */
	};

	struct Charges {
		double gate;              /* Gate charge, Unit: C */
		double drain;             /* Drain charge, Unit: C */
	};

	struct Capacitances {
		double gateSource;        /* Gate-source capacitance, Unit: F */
		double gateDrain;         /* Gate-drain capacitance, Unit: F */
	};

	AOSFETCompactModel();
	explicit AOSFETCompactModel(const Parameters &_parameters);

	void Initialize(const Parameters &_parameters);
	static Parameters DefaultParameters();

	double Mobility(double _vgs) const;
	double SurfacePotential(double _vgs, double _vch, int _maxIteration = 20, double _tolerance = 1e-8) const;
	double CalculateDriftCurrent(double _vgs, double _vds) const;
	double CalculateLeakageCurrent(double _vgs, double _vds) const;
	double CalculateDrainCurrent(double _vgs, double _vds) const;
	Charges CalculateCharges(double _vgs, double _vds) const;
	Capacitances CalculateCapacitances(double _vgs, double _vds, double _delta = 1e-3) const;

	Parameters parameters;

private:
	void UpdateDerivedParameters();
	double LimExp(double _value) const;
	double GateNormalized(double _vgs) const;
	double DrainNormalized(double _vds) const;
	double InitialSurfacePotentialGuess(double _vgs, double _vds) const;

	double mobilityVrhExponent;
	double voltageNormalization;
	double thermalVoltage;
	double trapCoefficient;
	double deepStateCoefficient;
	double leakagePrefactor;
};

#endif /* AOSFETCOMPACTMODEL_H_ */
