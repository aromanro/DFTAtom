#include <iostream>
#include <iomanip>
#include <vector>
#include <algorithm>
#include <fstream>
#include <cmath>
#include <stdexcept>

#include "PoissonSolver.h"

#include "Integral.h"
#include "VWNExcCor.h"

#include "ExcCor.h"

#include "DFTAtom.h"

namespace
{
	class SCFIteration
	{
	public:
		SCFIteration(double initialAlpha, int limit) : maxSteps(limit), alpha(initialAlpha)
		{
			if (!(alpha >= 0. && alpha < 1.))
				throw std::invalid_argument("Density mixing must be at least 0 and less than 1.");
		}

		const int maxSteps;

		double Damping() const { return alpha; }

		bool Check(int step, double energy, bool levelsConverged)
		{
			if (!std::isfinite(energy))
				throw std::domain_error("Non-finite SCF energy.");

			const double change = step == 0 ? 0. : energy - previousEnergy;
			if (levelsConverged && previousLevelsConverged && std::abs(change) < 1E-11 * std::abs(energy))
			{
				converged = true;
				return true;
			}

			// Damp sustained oscillation, ignoring reversals that already decay rapidly.
			// Increase the old-density weight for both spins, leaving the input setting intact.
			const bool oscillating = change * previousChange < 0. && std::abs(change) > 0.7 * std::abs(previousChange);
			reversals = oscillating ? reversals + 1 : 0;
			if (reversals >= 4 && alpha < 0.8)
			{
				alpha = std::min(0.8, alpha + 0.1);
				std::cout << "Oscillating SCF, increasing density mixing to " << alpha << std::endl;
				reversals = 0;
			}

			previousChange = change;
			previousEnergy = energy;
			previousLevelsConverged = levelsConverged;
			return false;
		}

		bool Report() const
		{
			if (converged)
				std::cout << std::endl << "Finished!" << std::endl << std::endl;
			else
				std::cout << "SCF did not converge after " << maxSteps << " iterations." << std::endl;
			return converged;
		}

	private:
		double alpha;
		double previousEnergy = 0.;
		double previousChange = 0.;
		int reversals = 0;
		bool previousLevelsConverged = false;
		bool converged = false;
	};
}

namespace DFT {

	const char DFTAtom::orb[] = { 's', 'p', 'd', 'f' };


	void DFTAtom::NormalizeUniform(std::vector<double>& Psi, double h)
	{
		std::vector<double> result2(Psi.size());
		for (int i = 0; i < result2.size(); ++i)
			result2[i] = Psi[i] * Psi[i];

		const double integralForSquare = DFT::Integral::Simpson38(h, result2);
		const double unorm = 1. / sqrt(integralForSquare);

		for (double& p : Psi)
			p *= unorm;
	}



	void DFTAtom::NormalizeNonUniform(std::vector<double>& Psi, double Rp, double deltaGrid)
	{
		std::vector<double> result2(Psi.size());
		for (int i = 0; i < result2.size(); ++i)
		{
			// if nonuniform, convert the function back!!!!!
			Psi[i] *= exp(i * deltaGrid * 0.5);

			result2[i] = Psi[i] * Psi[i];

			// if nonuniform, do the change for dr	
			const double cnst = Rp * deltaGrid * exp(deltaGrid * i);
			result2[i] *= cnst;
		}

		const double integralForSquare = DFT::Integral::Simpson38(1, result2); // for nonuniform case the step is 1
		const double unorm = 1. / sqrt(integralForSquare);

		for (double& p : Psi)
			p *= unorm;
	}



	void DFTAtom::CalculateUniformLDA(int Z, int MultigridLevels, double initialAlpha, double MaxR)
	{
		static const double energyErr = 1E-12;
		SCFIteration scf(initialAlpha, 100);
		const int NumGridNodes = PoissonSolver::GetNumberOfNodes(MultigridLevels);
		const int NumSteps = NumGridNodes - 1;
		const double h = MaxR / NumSteps;

		std::cout << "Computing atom with Z=" << Z << " using LDA with uniform grid" << std::endl;

		std::vector<double> density(NumGridNodes);

		Potential potential;
		potential.m_potentialValues.resize(NumGridNodes);


		std::vector<Subshell> levels = AufbauPrinciple::GetSubshells(Z);
		std::sort(levels.begin(), levels.end());


		const double volume = 4. / 3. * M_PI * MaxR * MaxR * MaxR;
		const double constDens = Z / volume;

		density[0] = 0;
		for (int i = 1; i < NumGridNodes; ++i)
			density[i] = constDens;


		PoissonSolver poissonSolver(MultigridLevels);

		std::vector<double> UHartree = poissonSolver.SolvePoissonUniform(Z, MaxR, density);
		std::vector<double> Vexc = VWNExchCor::Vexc(density);


		potential.m_potentialValues[0] = 0;
		for (int i = 1; i < NumGridNodes; ++i)
		{
			const double realPos = h * i;
			potential.m_potentialValues[i] = (-Z + UHartree[i]) / realPos + Vexc[i];
		}

		for (int sp = 0; sp < scf.maxSteps; ++sp)
		{
			const double alpha = scf.Damping();
			const double oneMinusAlpha = 1. - alpha;
			std::cout << "Step: " << sp << std::endl;

			double Eelectronic = 0;

			std::vector<double> newDensity(NumGridNodes, 0);

			Numerov<NumerovFunctionRegularGrid> numerov(potential, 0, MaxR, NumGridNodes);

			bool reallyConverged = true;
			double BottomEnergy = -double(Z) * Z - 1.;

			LoopOverLevels(numerov, levels, newDensity, Eelectronic, BottomEnergy, NumSteps, MaxR, h, reallyConverged, energyErr);

			for (int i = 1; i < NumGridNodes; ++i)
			{
				const double position = i * h;

				// 4 * M_PI appears because we're in spherical coordinates
				// the actual integration for the 'true' wavefunction gives a 4 M_PI
				// the radial wavefunction is actually u / r, whence also the division by position * position to get the true density

				newDensity[i] /= fourM_PI * position * position;
				density[i] = alpha * density[i] + oneMinusAlpha * newDensity[i];
			}


			UHartree = poissonSolver.SolvePoissonUniform(Z, MaxR, density);
			Vexc = VWNExchCor::Vexc(density);

			// Nuclear energy:
			std::vector<double> nuclear(NumGridNodes);

			// Exchange-correlation energy:
			std::vector<double> exccor(NumGridNodes);

			std::vector<double> eexcDeriv = VWNExchCor::eexcDif(density);

			// Hartree energy:
			std::vector<double> hartree(NumGridNodes);

			// potential energy:
			std::vector<double> potentiale(NumGridNodes);

			potential.m_potentialValues[0] = 0;
			nuclear[0] = 0;
			exccor[0] = 0;
			eexcDeriv[0] = 0;
			hartree[0] = 0;
			potentiale[0] = 0;

			for (int i = 1; i < NumGridNodes; ++i)
			{
				const double position = i * h;

				potential.m_potentialValues[i] = (-Z + UHartree[i]) / position + Vexc[i];

				const double positiondensity = position * density[i];

				nuclear[i] = Z * positiondensity;

				const double position2density = position * position * density[i];

				exccor[i] = position2density * Vexc[i];
				eexcDeriv[i] = position2density * eexcDeriv[i];
				hartree[i] = positiondensity * UHartree[i];

				potentiale[i] = position2density * potential.m_potentialValues[i];
			}

			const double Enuclear = -fourM_PI * DFT::Integral::Simpson38(h, nuclear);

			double Exc = 4 * M_PI * DFT::Integral::Simpson38(h, exccor);

			const double eExcDif = fourM_PI * DFT::Integral::Simpson38(h, eexcDeriv);
			Exc += eExcDif;

			const double Ehartree = -2 * M_PI * DFT::Integral::Simpson38(h, hartree);

			const double Epotential = fourM_PI * DFT::Integral::Simpson38(h, potentiale);

			const double Ekinetic = Eelectronic - Epotential;
			const double Etotal = Eelectronic + Ehartree + eExcDif;

			std::cout << "Etotal = " <<  std::fixed << std::setprecision(6) << Etotal << " Ekin = " << std::fixed << std::setprecision(6) << Ekinetic << " Ecoul = " << std::fixed << std::setprecision(6) << -Ehartree << " Eenuc = " << std::fixed << std::setprecision(6) << Enuclear << " Exc = " << std::fixed << std::setprecision(6) << Exc << std::endl;

			if (scf.Check(sp, Etotal, reallyConverged))
				break;

			std::cout << "********************************************************************************" << std::endl;
		}

		if (!scf.Report()) return;

		// sort levels by energy, just in case the energy values for levels do not come up as in the expected order (there are exceptions to the aufbau principle, too)
		std::sort(levels.begin(), levels.end(), [](const auto& val1, const auto& val2) -> bool { return val1.E < val2.E; });

		for (const auto& level : levels)
			std::cout << level.m_N + 1 << orb[level.m_L] << level.m_nrElectrons << " ";
	}


	void DFTAtom::LoopOverLevels(Numerov<NumerovFunctionRegularGrid> &numerov, std::vector<Subshell>& levels, std::vector<double>& newDensity, double& Eelectronic, double& BottomEnergy, int NumSteps, double MaxR, double h, bool& reallyConverged, double energyErr, bool lda, bool isAlpha)
	{
		for (auto& level : levels)
		{
			const int NumNodes = level.m_N - level.m_L;

			double TopEnergy = 50;

			// locate the interval to search into by using the number of nodes of the wavefunction

			LocateInterval(numerov, TopEnergy, BottomEnergy, MaxR, level.m_L, NumSteps, NumNodes, energyErr);

			// ***************************************************************************************************************************

			// locate the solution using the bisection method on the interval found above

			// it's the shooting method, it's supposed to shoot for 'zero' in the origin
			// sometimes it gets far away (whence the 1E15 comparison below)
			// the errors are too big, the line with the comment 'now really solve it' shoots from both 'infinity' and zero, matching the solutions in between				
			// there is another method that could be used, to shoot from both directions and do the match trying to have a fit for the derivative, for now I won't use it

			double delta = numerov.SolveSchrodingerSolutionInZero(MaxR, level.m_L, BottomEnergy, NumSteps);
			const bool sgnBottom = delta > 0;

			bool didNotConverge = true;
			for (int i = 0; i < 500; ++i)
			{
				level.E = (TopEnergy + BottomEnergy) / 2;

				delta = numerov.SolveSchrodingerSolutionInZero(MaxR, level.m_L, level.E, NumSteps);
				if ((delta > 0) == sgnBottom)
					BottomEnergy = level.E;
				else
					TopEnergy = level.E;

				const double absdelta = abs(delta);
				if (TopEnergy - BottomEnergy < energyErr && !isnan(absdelta) && absdelta < 1E15)
				{
					didNotConverge = false;
					break;
				}
			}
			level.E = BottomEnergy;

			// ***************************************************************************************************************************

			if (didNotConverge)
				reallyConverged = false;

			BottomEnergy = level.E - 3; // can happen sometimes to have it lower (see for example W, 4f is higher than 5s) 

			// now really solve it	
			long int matchPoint;
			std::vector<double> result = numerov.SolveSchrodingerMatchSolutionCompletely(MaxR, level.m_L, level.E, NumSteps, matchPoint);
			NormalizeUniform(result, h);

			std::cout << "Energy ";
			if (!lda)
			{
				if (isAlpha)
					std::cout << "alpha ";
				else
					std::cout << "beta ";
			}
			std::cout << level.m_N + 1 << orb[level.m_L] << ": " << std::fixed << std::setprecision(6) << level.E << " Num nodes: " << NumNodes << std::endl;

			for (std::size_t i = 0; i < result.size(); ++i)
				newDensity[i] += level.m_nrElectrons * result[i] * result[i];

			Eelectronic += level.m_nrElectrons * level.E;
		}
	}


	void DFTAtom::LocateInterval(Numerov<NumerovFunctionRegularGrid>& numerov, double& TopEnergy, double& BottomEnergy, double MaxR, int L, int NumSteps, int NumNodes, double energyErr)
	{
		double toe = TopEnergy;
		double boe = BottomEnergy;
		double deltaEnergy = toe - boe;
		while (deltaEnergy > energyErr)
		{
			const double E = (toe + boe) / 2;

			int NumNodesCounted;
			numerov.SolveSchrodingerCountNodes(MaxR, L, E, NumSteps, NumNodes, NumNodesCounted);

			if (NumNodesCounted > NumNodes)
				toe = E;
			else
				boe = E;

			deltaEnergy = toe - boe;
		}
		TopEnergy = toe;

		boe = BottomEnergy;
		deltaEnergy = toe - boe;
		while (deltaEnergy > energyErr)
		{
			const double E = (toe + boe) / 2;

			int NumNodesCounted;
			numerov.SolveSchrodingerCountNodes(MaxR, L, E, NumSteps, NumNodes, NumNodesCounted);

			if (NumNodesCounted < NumNodes)
				boe = E;
			else
				toe = E;

			deltaEnergy = toe - boe;
		}
		BottomEnergy = toe;
	}


	void DFTAtom::CalculateNonUniformDensity(std::vector<double>& density, double alpha, double oneMinusAlpha, double deltaGrid, double Rp, int NumGridNodes, Numerov<NumerovFunctionNonUniformGrid>& numerov, std::vector<Subshell>& levels, std::vector<double>& newDensity, double& Eelectronic, double& BottomEnergy, int NumSteps, double MaxR, double h, bool& reallyConverged, double energyErr, bool lda, bool isAlpha)
	{
		LoopOverLevels(numerov, levels, newDensity, Eelectronic, BottomEnergy, NumSteps, Rp, deltaGrid, reallyConverged, energyErr, lda, isAlpha);

		for (int i = 1; i < NumGridNodes; ++i)
		{
			const double position = Rp * (exp(i * deltaGrid) - 1.);

			// 4 * M_PI appears because we're in spherical coordinates
			// the actual integration for the 'true' wavefunction gives a 4 M_PI
			// the radial wavefunction is actually u / r, whence also the division by position * position to get the true density

			newDensity[i] /= fourM_PI * position * position;
			density[i] = alpha * density[i] + oneMinusAlpha * newDensity[i];
		}
	}


	void DFTAtom::CalculateNonUniformLDA(int Z, int MultigridLevels, double initialAlpha, double MaxR, double deltaGrid)
	{
		static const double energyErr = 1E-12; 
		SCFIteration scf(initialAlpha, 100);
		
		const int NumGridNodes = PoissonSolver::GetNumberOfNodes(MultigridLevels);

		const int NumSteps = NumGridNodes - 1;
		const double Rp = MaxR / (exp(NumSteps * deltaGrid) - 1.);

		std::cout << "Computing atom with Z=" << Z << " using LDA with non-uniform grid" << std::endl;

		std::vector<double> density(NumGridNodes);

		Potential potential;
		potential.m_potentialValues.resize(NumGridNodes);


		std::vector<Subshell> levels = AufbauPrinciple::GetSubshells(Z);
		std::sort(levels.begin(), levels.end());

		const double volume = fourM_PI / 3. * MaxR * MaxR * MaxR;
		const double constDens = Z / volume;

		density[0] = 0;
		for (int i = 1; i < NumGridNodes; ++i)
			density[i] = constDens;


		PoissonSolver poissonSolver(MultigridLevels, deltaGrid);

		std::vector<double> UHartree = poissonSolver.SolvePoissonNonUniform(Z, MaxR, density);
		
		//std::vector<double> Vexc = DFT::ChachiyoExchCor<DFT::ChachiyoExchCorImprovedParam>::Vexc(density);
		std::vector<double> Vexc = VWNExchCor::Vexc(density);


		potential.m_potentialValues[0] = 0;
		for (int i = 1; i < NumGridNodes; ++i)
		{
			const double realPos = Rp * (exp(i * deltaGrid) - 1.);
			potential.m_potentialValues[i] = (-Z + UHartree[i]) / realPos + Vexc[i];
		}

		for (int sp = 0; sp < scf.maxSteps; ++sp)
		{
			const double alpha = scf.Damping();
			const double oneMinusAlpha = 1. - alpha;
			std::cout << "Step: " << sp << std::endl;

			double Eelectronic = 0;

			std::vector<double> newDensity(NumGridNodes, 0);

			Numerov<NumerovFunctionNonUniformGrid> numerov(potential, deltaGrid, MaxR, NumGridNodes);
			
			bool reallyConverged = true;
			double BottomEnergy = -double(Z) * Z - 1.;

			CalculateNonUniformDensity(density, alpha, oneMinusAlpha, deltaGrid, Rp, NumGridNodes, numerov, levels, newDensity, Eelectronic, BottomEnergy, NumSteps, Rp, deltaGrid, reallyConverged, energyErr);

			UHartree = poissonSolver.SolvePoissonNonUniform(Z, MaxR, density);
			//Vexc = DFT::ChachiyoExchCor<DFT::ChachiyoExchCorImprovedParam>::Vexc(density);
			Vexc = DFT::VWNExchCor::Vexc(density);

			// Nuclear energy:
			std::vector<double> nuclear(NumGridNodes);
			
			// Exchange-correlation energy:
			std::vector<double> exccor(NumGridNodes);

			//std::vector<double> eexcDeriv = DFT::ChachiyoExchCor<DFT::ChachiyoExchCorImprovedParam>::eexcDif(density);
			std::vector<double> eexcDeriv = DFT::VWNExchCor::eexcDif(density);

			// Hartree energy:
			std::vector<double> hartree(NumGridNodes);

			// potential energy:
			std::vector<double> potentiale(NumGridNodes);

			potential.m_potentialValues[0] = 0;
			nuclear[0] = 0;
			exccor[0] = 0;
			eexcDeriv[0] = 0;
			hartree[0] = 0;
			potentiale[0] = 0;

			for (int i = 1; i < NumGridNodes; ++i)
			{
				const double expD = exp(deltaGrid * i);
				const double position = Rp * (expD - 1.);

				const double cnst = Rp * deltaGrid * expD;

				potential.m_potentialValues[i] = (-Z + UHartree[i]) / position + Vexc[i];

				const double positiondensity = position * density[i] * cnst;

				nuclear[i] = Z * positiondensity;

				const double position2density = position * position * density[i] * cnst;

				exccor[i] = position2density * Vexc[i];
				eexcDeriv[i] = position2density * eexcDeriv[i];
				hartree[i] = positiondensity * UHartree[i];

				potentiale[i] = position2density * potential.m_potentialValues[i];
			}

			const double Enuclear = -fourM_PI * DFT::Integral::Simpson38(1, nuclear);
			double Exc = fourM_PI * DFT::Integral::Simpson38(1, exccor);

			const double eExcDif = fourM_PI * DFT::Integral::Simpson38(1, eexcDeriv);
			Exc += eExcDif;
			
			const double Ehartree = -2 * M_PI * DFT::Integral::Simpson38(1, hartree);

			const double Epotential = fourM_PI * DFT::Integral::Simpson38(1, potentiale);

			const double Ekinetic = Eelectronic - Epotential;
			const double Etotal = Eelectronic + Ehartree + eExcDif;

			std::cout << "Etotal = " << std::fixed << std::setprecision(6) << Etotal << " Ekin = " << std::fixed << std::setprecision(6) << Ekinetic << " Ecoul = " << std::fixed << std::setprecision(6) << -Ehartree << " Eenuc = " << std::fixed << std::setprecision(6) << Enuclear << " Exc = " << std::fixed << std::setprecision(6) << Exc << std::endl;

			if (scf.Check(sp, Etotal, reallyConverged))
				break;

			std::cout << "********************************************************************************" << std::endl;
		}

		if (!scf.Report()) return;

		// sort levels by energy, just in case the energy values for levels do not come up as in the expected order (there are exceptions to the aufbau principle, too)
		std::sort(levels.begin(), levels.end(), [](const auto& val1, const auto& val2) -> bool { return val1.E < val2.E; });

		for (const auto& level : levels)
			std::cout << level.m_N + 1 << orb[level.m_L] << level.m_nrElectrons << " ";
	}

	void DFTAtom::LoopOverLevels(Numerov<NumerovFunctionNonUniformGrid>& numerov, std::vector<Subshell>& levels, std::vector<double>& newDensity, double& Eelectronic, double& BottomEnergy, int NumSteps, double Rp, double deltaGrid, bool& reallyConverged, double energyErr, bool lda, bool isAlpha)
	{
		for (auto& level : levels)
		{
			const int NumNodes = level.m_N - level.m_L;

			double TopEnergy = 50;

			// locate the interval to search into by using the number of nodes of the wavefunction
			LocateInterval(numerov, TopEnergy, BottomEnergy, level.m_L, NumSteps, NumNodes, energyErr);

			// ***************************************************************************************************************************

			// locate the solution using the bisection method on the interval found above

			// it's the shooting method, it's supposed to shoot for 'zero' in the origin
			// sometimes it gets far away (whence the 1E15 comparison below)
			// the errors are too big, the line with the comment 'now really solve it' shoots from both 'infinity' and zero, matching the solutions in between				
			// there is another method that could be used, to shoot from both directions and do the match trying to have a fit for the derivative, for now I won't use it

			double delta = numerov.SolveSchrodingerSolutionInZero(NumSteps, level.m_L, BottomEnergy, NumSteps);
			const bool sgnBottom = delta > 0;

			bool didNotConverge = true;
			for (int i = 0; i < 500; ++i)
			{
				level.E = (TopEnergy + BottomEnergy) / 2;

				delta = numerov.SolveSchrodingerSolutionInZero(NumSteps, level.m_L, level.E, NumSteps);
				if ((delta > 0) == sgnBottom)
					BottomEnergy = level.E;
				else
					TopEnergy = level.E;

				const double absdelta = abs(delta);
				if (TopEnergy - BottomEnergy < energyErr && !isnan(absdelta) && absdelta < 1E15)
				{
					didNotConverge = false;
					break;
				}
			}
			level.E = BottomEnergy;

			// ***************************************************************************************************************************

			if (didNotConverge)
				reallyConverged = false;

			BottomEnergy = level.E - 3; // can happen sometimes to have it lower (see for example W, 4f is higher than 5s) 

			// now really solve it	
			long int matchPoint;
			std::vector<double> result = numerov.SolveSchrodingerMatchSolutionCompletely(NumSteps, level.m_L, level.E, NumSteps, matchPoint);
			NormalizeNonUniform(result, Rp, deltaGrid);

			std::cout << "Energy ";
			if (!lda)
			{
				if (isAlpha)
					std::cout << "alpha ";
				else
					std::cout << "beta ";
			}
			std::cout << level.m_N + 1 << orb[level.m_L] << ": " << std::fixed << std::setprecision(6) << level.E << " Num nodes: " << NumNodes << std::endl;

			for (std::size_t i = 0; i < result.size(); ++i)
				newDensity[i] += level.m_nrElectrons * result[i] * result[i];

			Eelectronic += level.m_nrElectrons * level.E;
		}
	}


	void DFTAtom::LocateInterval(Numerov<NumerovFunctionNonUniformGrid>& numerov, double& TopEnergy, double& BottomEnergy, int L, int NumSteps, int NumNodes, double energyErr)
	{
		double toe = TopEnergy;
		double boe = BottomEnergy;
		double deltaEnergy = toe - boe;
		while (deltaEnergy > energyErr)
		{
			const double E = (toe + boe) / 2;

			int NumNodesCounted;
			numerov.SolveSchrodingerCountNodes(NumSteps, L, E, NumSteps, NumNodes, NumNodesCounted);

			if (NumNodesCounted > NumNodes)
				toe = E;
			else
				boe = E;

			deltaEnergy = toe - boe;
		}
		TopEnergy = toe;

		boe = BottomEnergy;
		deltaEnergy = toe - boe;
		while (deltaEnergy > energyErr)
		{
			const double E = (toe + boe) / 2;

			int NumNodesCounted;
			numerov.SolveSchrodingerCountNodes(NumSteps, L, E, NumSteps, NumNodes, NumNodesCounted);

			if (NumNodesCounted < NumNodes)
				boe = E;
			else
				toe = E;

			deltaEnergy = toe - boe;
		}
		BottomEnergy = toe;
	}


//**********************************************************************************************************************************
// LSDA code
//**********************************************************************************************************************************

	void DFTAtom::InitializeLevels(int Z, int& numAlphaElectrons, int& numBetaElectrons, std::vector<Subshell>& levelsAlpha, std::vector<Subshell>& levelsBeta)
	{
		levelsAlpha = AufbauPrinciple::GetSubshells(Z);
		std::sort(levelsAlpha.begin(), levelsAlpha.end());

		levelsBeta = levelsAlpha;

		numAlphaElectrons = 0;
		for (int i = 0; i < levelsAlpha.size(); ++i)
		{
			const int maxe = DFT::AufbauPrinciple::getMaxNrAlphaElectrons(levelsAlpha[i].m_L);
			if (levelsAlpha[i].m_nrElectrons >= maxe)
			{
				numAlphaElectrons += maxe;

				levelsAlpha[i].m_nrElectrons = maxe;
				levelsBeta[i].m_nrElectrons -= maxe;
			}
			else
			{
				numAlphaElectrons += levelsAlpha[i].m_nrElectrons;
				levelsBeta[i].m_nrElectrons = 0;
			}
		}
		levelsBeta.erase(std::remove_if(levelsBeta.begin(), levelsBeta.end(), [](Subshell& l) { return l.m_nrElectrons == 0; }), levelsBeta.end());

		numBetaElectrons = Z - numAlphaElectrons;
	}


	// basically one needs to go with two densities instead of one
	// the Poisson solver will solve for the sum of the two,
	// but Schrodinger is solved for different effective potentials


	void DFTAtom::CalculateUniformLSDA(int Z, int MultigridLevels, double initialAlpha, double MaxR)
	{
		static const double energyErr = 1E-12;
		SCFIteration scf(initialAlpha, 150);
		const int NumGridNodes = PoissonSolver::GetNumberOfNodes(MultigridLevels);
		const int NumSteps = NumGridNodes - 1;
		const double h = MaxR / NumSteps;

		std::cout << "Computing atom with Z=" << Z << " using LSDA with uniform grid" << std::endl;

		std::vector<double> density(NumGridNodes);
		std::vector<double> densityAlpha(NumGridNodes);
		std::vector<double> densityBeta(NumGridNodes);

		Potential potentialAlpha;
		potentialAlpha.m_potentialValues.resize(NumGridNodes);
		Potential potentialBeta;
		potentialBeta.m_potentialValues.resize(NumGridNodes);

		int numAlphaElectrons, numBetaElectrons;
		std::vector<Subshell> levelsAlpha, levelsBeta;
		InitializeLevels(Z, numAlphaElectrons, numBetaElectrons, levelsAlpha, levelsBeta);


		const double volume = 4. / 3. * M_PI * MaxR * MaxR * MaxR;
		const double constDensAlpha = numAlphaElectrons / volume;
		const double constDensBeta = numBetaElectrons / volume;
		densityAlpha[0] = densityBeta[0] = density[0] = 0;
		for (int i = 1; i < NumGridNodes; ++i)
		{
			densityAlpha[i] = constDensAlpha;
			densityBeta[i] = constDensBeta;
			density[i] = constDensAlpha + constDensBeta;
		}

		PoissonSolver poissonSolver(MultigridLevels);

		std::vector<double> UHartree = poissonSolver.SolvePoissonUniform(Z, MaxR, density);

		std::vector<double> va;
		std::vector<double> vb;

		std::vector<double> Vexc = VWNExchCor::Vexc(densityAlpha, densityBeta, va, vb);

		potentialAlpha.m_potentialValues[0] = 0;
		potentialBeta.m_potentialValues[0] = 0;
		for (int i = 1; i < NumGridNodes; ++i)
		{
			const double realPos = h*i;
			const double U = (-Z + UHartree[i]) / realPos;

			potentialAlpha.m_potentialValues[i] = U + va[i];
			potentialBeta.m_potentialValues[i] = U + vb[i];
		}

		for (int sp = 0; sp < scf.maxSteps; ++sp)
		{
			const double alpha = scf.Damping();
			const double oneMinusAlpha = 1. - alpha;
			std::cout << "Step: " << sp << std::endl;

			double Eelectronic = 0;

			std::vector<double> newDensity(NumGridNodes, 0);

			Numerov<NumerovFunctionRegularGrid> numerovAlpha(potentialAlpha, 0, MaxR, NumGridNodes);

			bool reallyConverged1 = true;
			double BottomEnergy = -double(Z) * Z - 1.;

			LoopOverLevels(numerovAlpha, levelsAlpha, newDensity, Eelectronic, BottomEnergy, NumSteps, MaxR, h, reallyConverged1, energyErr, false, true);

			for (int i = 1; i < NumGridNodes; ++i)
			{
				const double position = i * h;

				// 4 * M_PI appears because we're in spherical coordinates
				// the actual integration for the 'true' wavefunction gives a 4 M_PI
				// the radial wavefunction is actually u / r, whence also the division by position * position to get the true density

				newDensity[i] /= fourM_PI * position * position;
				densityAlpha[i] = alpha * densityAlpha[i] + oneMinusAlpha * newDensity[i];
			}

			for (int i = 0; i < NumGridNodes; ++i)
				newDensity[i] = 0;

			Numerov<NumerovFunctionRegularGrid> numerovBeta(potentialBeta, 0, MaxR, NumGridNodes);

			bool reallyConverged2 = true;
			BottomEnergy = -double(Z) * Z - 1.;

			LoopOverLevels(numerovBeta, levelsBeta, newDensity, Eelectronic, BottomEnergy, NumSteps, MaxR, h, reallyConverged2, energyErr, false, false);

			for (int i = 1; i < NumGridNodes; ++i)
			{
				const double position = i * h;

				// 4 * M_PI appears because we're in spherical coordinates
				// the actual integration for the 'true' wavefunction gives a 4 M_PI
				// the radial wavefunction is actually u / r, whence also the division by position * position to get the true density

				newDensity[i] /= fourM_PI * position * position;
				densityBeta[i] = alpha * densityBeta[i] + oneMinusAlpha * newDensity[i];
			}


			for (int i = 1; i < NumGridNodes; ++i)
				density[i] = densityAlpha[i] + densityBeta[i];



			UHartree = poissonSolver.SolvePoissonUniform(Z, MaxR, density);
			Vexc = DFT::VWNExchCor::Vexc(densityAlpha, densityBeta, va, vb);

			// Nuclear energy:
			std::vector<double> nuclear(NumGridNodes);

			// Exchange-correlation energy:
			std::vector<double> exccor(NumGridNodes);

			std::vector<double> eexcDeriv = DFT::VWNExchCor::eexcDif(densityAlpha, densityBeta);

			// Hartree energy:
			std::vector<double> hartree(NumGridNodes);

			// potential energy:
			std::vector<double> potentiale(NumGridNodes);

			potentialAlpha.m_potentialValues[0] = potentialBeta.m_potentialValues[0] = 0;
			nuclear[0] = exccor[0] = eexcDeriv[0] = hartree[0] = potentiale[0] = 0;

			for (int i = 1; i < NumGridNodes; ++i)
			{
				const double position = i * h;

				const double U = (-Z + UHartree[i]) / position;

				potentialAlpha.m_potentialValues[i] = U + va[i];
				potentialBeta.m_potentialValues[i] = U + vb[i];

				const double positiondensity = position * density[i];

				nuclear[i] = Z * positiondensity;

				const double position2 = position * position;
				const double position2density = position2 * density[i];

				exccor[i] = position2density * Vexc[i];
				eexcDeriv[i] = position2density * eexcDeriv[i];
				hartree[i] = positiondensity * UHartree[i];

				potentiale[i] = position2 * (densityAlpha[i] * potentialAlpha.m_potentialValues[i] + densityBeta[i] * potentialBeta.m_potentialValues[i]);
			}

			const double Enuclear = -fourM_PI * DFT::Integral::Simpson38(h, nuclear);

			double Exc = 4 * M_PI * DFT::Integral::Simpson38(h, exccor);

			const double eExcDif = fourM_PI * DFT::Integral::Simpson38(h, eexcDeriv);
			Exc += eExcDif;

			const double Ehartree = -2 * M_PI * DFT::Integral::Simpson38(h, hartree);

			const double Epotential = fourM_PI * DFT::Integral::Simpson38(h, potentiale);

			const double Ekinetic = Eelectronic - Epotential;
			const double Etotal = Eelectronic + Ehartree + eExcDif;

			std::cout << "Etotal = " << std::fixed << std::setprecision(6) << Etotal << " Ekin = " << std::fixed << std::setprecision(6) << Ekinetic << " Ecoul = " << std::fixed << std::setprecision(6) << -Ehartree << " Eenuc = " << std::fixed << std::setprecision(6) << Enuclear << " Exc = " << std::fixed << std::setprecision(6) << Exc << std::endl;

			if (scf.Check(sp, Etotal, reallyConverged1 && reallyConverged2))
				break;

			std::cout << "********************************************************************************" << std::endl;
		}

		if (!scf.Report()) return;

		// sort levels by energy, just in case the energy values for levels do not come up as in the expected order (there are exceptions to the aufbau principle, too)
		std::sort(levelsAlpha.begin(), levelsAlpha.end(), [](const auto& val1, const auto& val2) -> bool { return val1.E < val2.E; });
		std::sort(levelsBeta.begin(), levelsBeta.end(), [](const auto& val1, const auto& val2) -> bool { return val1.E < val2.E; });

		std::cout << "Alpha: ";
		for (const auto& level : levelsAlpha)
			std::cout << level.m_N + 1 << orb[level.m_L] << level.m_nrElectrons << " ";

		std::cout << "\nBeta: ";
		for (const auto& level : levelsBeta)
			std::cout << level.m_N + 1 << orb[level.m_L] << level.m_nrElectrons << " ";
	}


	void DFTAtom::CalculateNonUniformLSDA(int Z, int MultigridLevels, double initialAlpha, double MaxR, double deltaGrid)
	{
		static const double energyErr = 1E-12;
		SCFIteration scf(initialAlpha, 150);
		const int NumGridNodes = PoissonSolver::GetNumberOfNodes(MultigridLevels);
		const int NumSteps = NumGridNodes - 1;
		const double Rp = MaxR / (exp(NumSteps * deltaGrid) - 1.);

		std::cout << "Computing atom with Z=" << Z << " using LSDA with non-uniform grid" << std::endl;

		std::vector<double> density(NumGridNodes);
		std::vector<double> densityAlpha(NumGridNodes);
		std::vector<double> densityBeta(NumGridNodes);

		Potential potentialAlpha;
		potentialAlpha.m_potentialValues.resize(NumGridNodes);
		Potential potentialBeta;
		potentialBeta.m_potentialValues.resize(NumGridNodes);

		int numAlphaElectrons, numBetaElectrons;
		std::vector<Subshell> levelsAlpha, levelsBeta;
		InitializeLevels(Z, numAlphaElectrons, numBetaElectrons, levelsAlpha, levelsBeta);

		const double volume = fourM_PI / 3. * MaxR * MaxR * MaxR;

		const double constDensAlpha = numAlphaElectrons / volume;
		const double constDensBeta = numBetaElectrons / volume;
		densityAlpha[0] = densityBeta[0] = density[0] = 0;
		for (int i = 1; i < NumGridNodes; ++i)
		{
			densityAlpha[i] = constDensAlpha;
			densityBeta[i] = constDensBeta;
			density[i] = constDensAlpha + constDensBeta;
		}

		PoissonSolver poissonSolver(MultigridLevels, deltaGrid);

		std::vector<double> UHartree = poissonSolver.SolvePoissonNonUniform(Z, MaxR, density);

		std::vector<double> va;
		std::vector<double> vb;

		std::vector<double> Vexc = VWNExchCor::Vexc(densityAlpha, densityBeta, va, vb);

		potentialAlpha.m_potentialValues[0] = 0;
		potentialBeta.m_potentialValues[0] = 0;
		for (int i = 1; i < NumGridNodes; ++i)
		{
			const double realPos = Rp * (exp(i * deltaGrid) - 1.);
			const double U = (-Z + UHartree[i]) / realPos;

			potentialAlpha.m_potentialValues[i] = U + va[i];
			potentialBeta.m_potentialValues[i] = U + vb[i];
		}

		for (int sp = 0; sp < scf.maxSteps; ++sp)
		{
			const double alpha = scf.Damping();
			const double oneMinusAlpha = 1. - alpha;
			std::cout << "Step: " << sp << std::endl;

			double Eelectronic = 0;

			std::vector<double> newDensity(NumGridNodes, 0);

			Numerov<NumerovFunctionNonUniformGrid> numerovAlpha(potentialAlpha, deltaGrid, MaxR, NumGridNodes);

			bool reallyConverged1 = true;
			double BottomEnergy = -double(Z) * Z - 1.;

			CalculateNonUniformDensity(densityAlpha, alpha, oneMinusAlpha, deltaGrid, Rp, NumGridNodes, numerovAlpha, levelsAlpha, newDensity, Eelectronic, BottomEnergy, NumSteps, Rp, deltaGrid, reallyConverged1, energyErr, false, true);

			for (int i = 0; i < NumGridNodes; ++i)
				newDensity[i] = 0;

			Numerov<NumerovFunctionNonUniformGrid> numerovBeta(potentialBeta, deltaGrid, MaxR, NumGridNodes);

			bool reallyConverged2 = true;
			BottomEnergy = -double(Z) * Z - 1.;

			CalculateNonUniformDensity(densityBeta, alpha, oneMinusAlpha, deltaGrid, Rp, NumGridNodes, numerovBeta, levelsBeta, newDensity, Eelectronic, BottomEnergy, NumSteps, Rp, deltaGrid, reallyConverged2, energyErr, false, false);

			for (int i = 1; i < NumGridNodes; ++i)
				density[i] = densityAlpha[i] + densityBeta[i];

			UHartree = poissonSolver.SolvePoissonNonUniform(Z, MaxR, density);
			Vexc = DFT::VWNExchCor::Vexc(densityAlpha, densityBeta, va, vb);

			// Nuclear energy:
			std::vector<double> nuclear(NumGridNodes);

			// Exchange-correlation energy:
			std::vector<double> exccor(NumGridNodes);

			std::vector<double> eexcDeriv = DFT::VWNExchCor::eexcDif(densityAlpha, densityBeta);

			// Hartree energy:
			std::vector<double> hartree(NumGridNodes);

			// potential energy:
			std::vector<double> potentiale(NumGridNodes);

			potentialAlpha.m_potentialValues[0] = potentialBeta.m_potentialValues[0] = 0;
			nuclear[0] = exccor[0] = eexcDeriv[0] = hartree[0] = potentiale[0] = 0;

			for (int i = 1; i < NumGridNodes; ++i)
			{
				const double expD = exp(deltaGrid * i);
				const double position = Rp * (expD - 1.);

				const double cnst = Rp * deltaGrid * expD;
				const double U = (-Z + UHartree[i]) / position;

				potentialAlpha.m_potentialValues[i] = U + va[i];
				potentialBeta.m_potentialValues[i] = U + vb[i];

				const double positioncnst = position * cnst;
				const double positiondensity = positioncnst * density[i];

				nuclear[i] = Z * positiondensity;

				const double position2cnst = position * positioncnst;
				const double position2density = position2cnst * density[i];
				const double position2densityAlpha = position2cnst * densityAlpha[i];
				const double position2densityBeta = position2cnst * densityBeta[i];

				exccor[i] = position2density * Vexc[i];
				//exccor[i] = position2densityAlpha * va[i] + position2densityBeta * vb[i];
				eexcDeriv[i] = position2density * eexcDeriv[i];
				hartree[i] = positiondensity * UHartree[i];

				potentiale[i] = position2densityAlpha * potentialAlpha.m_potentialValues[i] + position2densityBeta * potentialBeta.m_potentialValues[i];
			}

			const double Enuclear = -fourM_PI * DFT::Integral::Simpson38(1, nuclear);
			double Exc = fourM_PI * DFT::Integral::Simpson38(1, exccor);

			const double eExcDif = fourM_PI * DFT::Integral::Simpson38(1, eexcDeriv);
			Exc += eExcDif;

			const double Ehartree = -2. * M_PI * DFT::Integral::Simpson38(1, hartree);

			const double Epotential = fourM_PI * DFT::Integral::Simpson38(1, potentiale);

			const double Ekinetic = Eelectronic - Epotential;
			const double Etotal = Eelectronic + Ehartree + eExcDif;

			std::cout << "Etotal = " << std::fixed << std::setprecision(6) << Etotal << " Ekin = " << std::fixed << std::setprecision(6) << Ekinetic << " Ecoul = " << std::fixed << std::setprecision(6) << -Ehartree << " Eenuc = " << std::fixed << std::setprecision(6) << Enuclear << " Exc = " << std::fixed << std::setprecision(6) << Exc << std::endl;

			if (scf.Check(sp, Etotal, reallyConverged1 && reallyConverged2))
				break;

			std::cout << "********************************************************************************" << std::endl;
		}

		if (!scf.Report()) return;

		// sort levels by energy, just in case the energy values for levels do not come up as in the expected order (there are exceptions to the aufbau principle, too)
		std::sort(levelsAlpha.begin(), levelsAlpha.end(), [](const auto& val1, const auto& val2) -> bool { return val1.E < val2.E; });
		std::sort(levelsBeta.begin(), levelsBeta.end(), [](const auto& val1, const auto& val2) -> bool { return val1.E < val2.E; });

		std::cout << "Alpha: ";
		for (const auto& level : levelsAlpha)
			std::cout << level.m_N + 1 << orb[level.m_L] << level.m_nrElectrons << " ";

		std::cout << "\nBeta: ";
		for (const auto& level : levelsBeta)
			std::cout << level.m_N + 1 << orb[level.m_L] << level.m_nrElectrons << " ";
	}
}