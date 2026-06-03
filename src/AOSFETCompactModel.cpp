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

#include "AOSFETCompactModel.h"
#include "formula.h"
#include <cmath>

AOSFETCompactModel::AOSFETCompactModel() {
	Initialize(DefaultParameters());
}

AOSFETCompactModel::AOSFETCompactModel(const Parameters &_parameters) {
	Initialize(_parameters);
}

void AOSFETCompactModel::Initialize(const Parameters &_parameters) {
	parameters = _parameters;
	UpdateDerivedParameters();
}

AOSFETCompactModel::Parameters AOSFETCompactModel::DefaultParameters() {
	Parameters params;

	params.q = 1.602e-19;
	params.k = 1.380649e-23;
	params.temperature = 300.0;
	params.tailTemperature = 400.0;
	params.eps0 = 8.854e-12;
	params.semiconductorPermittivity = params.eps0 * 10;
	params.nu0T0 = 1.0;
	params.flatBandVoltage = 0.15;
	params.width = 1e-6;
	params.length = 2e-6;
	params.trapDensity = 1e17;
	params.fermiReference = 0;
	params.oxideCapacitance = 8.854e-12 * 21 / 5e-9;
	params.overlapCapacitance = 30e-18;

	params.vrhThreshold = -1.5;
	params.percolationThreshold = -1.0;
	params.vrhPrefactor = 15.0;
	params.percolationPrefactor = 35.0;
	params.percolationExponent = 0.3;
	params.useConstantMobility = false;
	params.mobility = 0.0;

	params.leakageSwingFactor = 2.0;
	params.leakageSurfacePotentialReference = 0.15;
	params.currentFloor = 1e-17;

	return params;
}

void AOSFETCompactModel::UpdateDerivedParameters() {
	mobilityVrhExponent = 2 * ((parameters.tailTemperature / parameters.temperature) - 1);
	voltageNormalization = 2 * parameters.k * parameters.tailTemperature / parameters.q;
	thermalVoltage = parameters.k * parameters.temperature / parameters.q;

	double z = parameters.temperature / parameters.tailTemperature;
	double gammaProduct = (M_PI * z) / sin(M_PI * z);

	double trapTerm = parameters.q * parameters.semiconductorPermittivity * parameters.trapDensity
			* (parameters.k * parameters.tailTemperature / parameters.q) * gammaProduct
			* exp(parameters.fermiReference / (parameters.k * parameters.tailTemperature));
	trapCoefficient = sqrt(trapTerm) / parameters.oxideCapacitance;

	double deepStateTerm = parameters.q * parameters.semiconductorPermittivity * parameters.nu0T0
			* parameters.trapDensity * (parameters.k * parameters.temperature / parameters.q)
			* exp(parameters.fermiReference / (parameters.k * parameters.temperature));
	deepStateCoefficient = sqrt(deepStateTerm) / parameters.oxideCapacitance;

	double referenceMobility = Mobility(MAX(parameters.flatBandVoltage, 0));
	double leakageSqrtTerm = sqrt((parameters.q * parameters.semiconductorPermittivity * parameters.trapDensity)
			/ (2 * parameters.leakageSurfacePotentialReference));
	leakagePrefactor = (parameters.width / parameters.length) * referenceMobility
			* leakageSqrtTerm * thermalVoltage * thermalVoltage;
}

double AOSFETCompactModel::Mobility(double _vgs) const {
	if (parameters.useConstantMobility) {
		return parameters.mobility;
	}

	double baseVrh = MAX(_vgs - parameters.vrhThreshold, 1e-9);
	double basePercolation = MAX(_vgs - parameters.percolationThreshold, 1e-9);

	double mobilityVrhCm = parameters.vrhPrefactor * pow(baseVrh, mobilityVrhExponent);
	double mobilityPercolationCm = parameters.percolationPrefactor
			* pow(basePercolation, parameters.percolationExponent);

	double mobilityCm = (mobilityVrhCm * mobilityPercolationCm)
			/ (mobilityVrhCm + mobilityPercolationCm);
	return mobilityCm * 1e-4;
}

double AOSFETCompactModel::SurfacePotential(double _vgs, double _vch, int _maxIteration, double _tolerance) const {
	if (_vgs < parameters.flatBandVoltage) {
		return _vgs - parameters.flatBandVoltage;
	}

	double x = InitialSurfacePotentialGuess(_vgs, _vch);
	double normalizedTrapCoefficient = trapCoefficient / voltageNormalization;
	double normalizedDeepStateCoefficient = deepStateCoefficient / voltageNormalization;
	double normalizedGate = GateNormalized(_vgs);
	double normalizedDrain = DrainNormalized(_vch);

	for (int i = 0; i < _maxIteration; i++) {
		double expDeep = LimExp(x - normalizedDrain);
		double expTail = LimExp((x - normalizedDrain) * (parameters.tailTemperature / parameters.temperature));

		double f = (normalizedGate - x) - (normalizedTrapCoefficient * expDeep)
				- (normalizedDeepStateCoefficient * expTail);
		double df = -1 - (normalizedTrapCoefficient * expDeep)
				- (normalizedDeepStateCoefficient * (parameters.tailTemperature / parameters.temperature) * expTail);
		double d2f = -(normalizedTrapCoefficient * expDeep)
				- (normalizedDeepStateCoefficient * pow(parameters.tailTemperature / parameters.temperature, 2) * expTail);

		if (fabs(df) < 1e-12) {
			break;
		}

		double correction = (f / df) * (1 + (d2f * f) / (2 * df * df));
		x -= correction;

		if (fabs(correction) < _tolerance) {
			break;
		}
	}

	return x * voltageNormalization;
}

double AOSFETCompactModel::CalculateDriftCurrent(double _vgs, double _vds) const {
	double sourceSurfacePotential = SurfacePotential(_vgs, 0.0);
	double drainSurfacePotential = SurfacePotential(_vgs, _vds);

	double sourceChargeTerm = _vgs - parameters.flatBandVoltage - sourceSurfacePotential;
	double drainChargeTerm = _vgs - parameters.flatBandVoltage - drainSurfacePotential;

	double diffusionTerm = 2 * thermalVoltage * (drainSurfacePotential - sourceSurfacePotential);
	double driftTerm = 0.5 * (drainChargeTerm * drainChargeTerm - sourceChargeTerm * sourceChargeTerm);
	double channelTerm = diffusionTerm - driftTerm;

	double prefactor = Mobility(_vgs) * (parameters.width / parameters.length) * parameters.oxideCapacitance;
	return MAX(prefactor * channelTerm, 0.0);
}

double AOSFETCompactModel::CalculateLeakageCurrent(double _vgs, double _vds) const {
	double exponent = _vgs / (parameters.leakageSwingFactor * thermalVoltage);
	double saturationTerm = 1 - exp(-_vds / thermalVoltage);
	return leakagePrefactor * exp(exponent) * saturationTerm + parameters.currentFloor;
}

double AOSFETCompactModel::CalculateDrainCurrent(double _vgs, double _vds) const {
	if (_vgs < parameters.flatBandVoltage) {
		return CalculateLeakageCurrent(_vgs, _vds);
	} else {
		return CalculateDriftCurrent(_vgs, _vds);
	}
}

AOSFETCompactModel::Charges AOSFETCompactModel::CalculateCharges(double _vgs, double _vds) const {
	Charges charges;
	charges.gate = 0;
	charges.drain = 0;

	if (_vgs < parameters.flatBandVoltage) {
		return charges;
	}

	double sourceSurfacePotential = SurfacePotential(_vgs, 0.0);
	double drainSurfacePotential = SurfacePotential(_vgs, _vds);

	double sourceChargeTerm = _vgs - parameters.flatBandVoltage - sourceSurfacePotential;
	double drainChargeTerm = _vgs - parameters.flatBandVoltage - drainSurfacePotential;
	double chargeSum = sourceChargeTerm + drainChargeTerm;

	if (chargeSum < 1e-12) {
		return charges;
	}

	double gateNumerator = 2 * (sourceChargeTerm * sourceChargeTerm
			+ drainChargeTerm * drainChargeTerm + sourceChargeTerm * drainChargeTerm);
	double gateDenominator = 3 * chargeSum;
	charges.gate = parameters.width * parameters.length * parameters.oxideCapacitance
			* (gateNumerator / gateDenominator);

	double drainNumerator = 2 * (2 * pow(sourceChargeTerm, 3)
			+ 4 * sourceChargeTerm * sourceChargeTerm * drainChargeTerm
			+ 6 * sourceChargeTerm * drainChargeTerm * drainChargeTerm
			+ 3 * pow(drainChargeTerm, 3));
	double drainDenominator = 15 * chargeSum * chargeSum;
	charges.drain = parameters.width * parameters.length * parameters.oxideCapacitance
			* (drainNumerator / drainDenominator);

	return charges;
}

AOSFETCompactModel::Capacitances AOSFETCompactModel::CalculateCapacitances(double _vgs, double _vds, double _delta) const {
	Capacitances capacitances;

	Charges baseCharges = CalculateCharges(_vgs, _vds);
	Charges drainStepCharges = CalculateCharges(_vgs, _vds + _delta);
	double intrinsicGateDrainCap = -(drainStepCharges.gate - baseCharges.gate) / _delta;

	Charges gateStepCharges = CalculateCharges(_vgs + _delta, _vds);
	double gateGateCap = (gateStepCharges.gate - baseCharges.gate) / _delta;
	double intrinsicGateSourceCap = gateGateCap - intrinsicGateDrainCap;

	capacitances.gateSource = intrinsicGateSourceCap + parameters.overlapCapacitance;
	capacitances.gateDrain = intrinsicGateDrainCap + parameters.overlapCapacitance;

	if (_vgs < parameters.flatBandVoltage) {
		capacitances.gateSource = parameters.overlapCapacitance;
		capacitances.gateDrain = parameters.overlapCapacitance;
	}

	return capacitances;
}

double AOSFETCompactModel::LimExp(double _value) const {
	return exp(MIN(MAX(_value, -50.0), 50.0));
}

double AOSFETCompactModel::GateNormalized(double _vgs) const {
	return (_vgs - parameters.flatBandVoltage) / voltageNormalization;
}

double AOSFETCompactModel::DrainNormalized(double _vds) const {
	return _vds / voltageNormalization;
}

double AOSFETCompactModel::InitialSurfacePotentialGuess(double _vgs, double _vds) const {
	double normalizedGate = GateNormalized(_vgs);
	double normalizedDrain = DrainNormalized(_vds);
	if (normalizedGate <= 0) {
		return normalizedGate;
	}

	double normalizedTrapCoefficient = trapCoefficient / voltageNormalization;
	double logArgument = MAX(normalizedGate / normalizedTrapCoefficient, 1e-12);
	double sqrtTerm = (normalizedGate + 1) * (normalizedGate + 1)
			+ 2 * normalizedDrain + 2 * log(logArgument);

	if (sqrtTerm < 0) {
		return normalizedGate;
	}
	return normalizedGate * (sqrt(sqrtTerm) - normalizedGate - 1);
}
