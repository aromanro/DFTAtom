#include "PoissonSolver.h"

#include <cassert>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace DFT {

	PoissonSolver::PoissonSolver(int levels, double dGrid, int Ncoarse)
		: PhiLevels(levels), SourceLevels(levels), deltaGrid(dGrid), driftByLevel(levels), m_lowBoundary(0), m_highBoundary(0)
	{
		assert(Ncoarse >= 3);

		int size = Ncoarse;
		for (int i = levels - 1; i >= 0; --i)
		{
			PhiLevels[i].resize(size);
			SourceLevels[i].resize(size);
			size = size * 2 - 1;
		}

		// With this drift the three-point operator annihilates both constant
		// and linear-in-r potentials exactly on each exponential grid.
		double spacing = deltaGrid;
		for (double& drift : driftByLevel)
		{
			drift = std::tanh(0.5 * spacing);
			spacing *= 2;
		}
	}

	std::vector<double> PoissonSolver::SolvePoissonNonUniform(int Z, double maxRadius, const std::vector<double>& density)
	{
		auto& source = SourceLevels[0];
		if (density.size() != source.size())
			throw std::invalid_argument("Poisson density must include both radial grid endpoints.");

		const size_t last = source.size() - 1;
		const double Rp = maxRadius / std::expm1(last * deltaGrid);
		if (!(Rp > 0.) || !std::isfinite(Rp))
			throw std::invalid_argument("Invalid radius or exponential grid spacing.");
		FillRNonuniformR(source, maxRadius, deltaGrid);

		// In the node index, -U'' + delta U' = F = 4 pi r rho (dr/di)^2.
		// Include the outer endpoint because the last interior stencil uses it.
		source[0] = 0.;
		for (size_t i = 1; i <= last; ++i)
		{
			const double r = source[i];
			const double dr = deltaGrid * (Rp + r);
			source[i] = fourM_PI * r * density[i] * dr * dr;
		}

		// Match the leading truncation terms of the fitted operator with
		// F + (F'' - delta F' - delta^2 F)/12 for fourth-order accuracy.
		// Correct the physical source once. Coarser grids solve for residuals.
		const double halfDelta = 0.5 * deltaGrid;
		const double deltaSquared = deltaGrid * deltaGrid;
		double left = source[0];
		for (size_t i = 1; i < last; ++i)
		{
			const double center = source[i];
			const double right = source[i + 1];
			source[i] += ((left - 2. * center + right) - halfDelta * (right - left) - deltaSquared * center) / 12.;
			left = center;
		}

		SetBoundaries(0, Z);
		if (PhiLevels.back().size() == 3)
		{
			// Restriction eliminates every other unknown exactly. With one
			// interior node on the coarsest grid, a single pass in each
			// direction solves the system without any smoothing sweeps.
			auto& u = PhiLevels[0];
			std::fill(u.begin(), u.end(), 0.);
			u.back() = Z;
			const int lastLevel = static_cast<int>(PhiLevels.size()) - 1;
			for (int level = 1; level <= lastLevel; ++level)
				Restrict(level);
			GaussSeidel(lastLevel);
			for (int level = lastLevel; level > 0; --level)
				Prolong(level);
		}
		else
			FullCycle(1E-3, 1E-14);
		return PhiLevels[0];
	}

	void PoissonSolver::SetBoundaries(double lowBoundary, double highBoundary)
	{
		m_lowBoundary = lowBoundary;
		m_highBoundary = highBoundary;
	}

	// Form the second difference before adding the small source on fine grids.
	// The first derivative term vanishes on a uniform grid (delta = 0).
	static double Residual(const std::vector<double>& phi, const std::vector<double>& source, size_t i, double drift)
	{
		const double left = phi[i - 1] - phi[i];
		const double right = phi[i + 1] - phi[i];
		return source[i] + (left + right) - drift * (right - left);
	}

	double PoissonSolver::GaussSeidel(int lvl)
	{
		const std::vector<double>& Source = SourceLevels[lvl];
		std::vector<double>& Phi = PhiLevels[lvl];
		double error2 = 0;

		const int limit = static_cast<int>(Phi.size() - 1);

		for (size_t i = 1; i < limit; ++i)
		{
			const double savePhi = Phi[i];

			Phi[i] += 0.5 * Residual(Phi, Source, i, driftByLevel[lvl]);

			const double dif = savePhi - Phi[i];
			error2 += dif * dif;
		}

		return sqrt(error2);
	}

	double PoissonSolver::IterateGaussSeidel(int lvl, double errorMin, int iterno)
	{
		double err = 1E10;
		for (int i = 0; i < iterno; ++i)
		{
			err = GaussSeidel(lvl);

			if (err < errorMin) break;
		}

		return err;
	}


	void PoissonSolver::Initialize(double errorMin)
	{
		std::fill(PhiLevels[0].begin(), PhiLevels[0].end(), 0);

		for (int i = 1; i < SourceLevels.size(); ++i)
		{
			const int im1 = i - 1;

			const int limit = static_cast<int>(SourceLevels[i].size() - 1);
			for (int p = 1; p < limit; ++p)
			{
				const int twop = 2 * p;

				SourceLevels[i][p] = 4 * SourceLevels[im1][twop];
				PhiLevels[i][p] = 0;
			}

			SourceLevels[i][0] = SourceLevels[i][limit] = 0;
			PhiLevels[i][0] = PhiLevels[i][limit] = 0;
		}

		const int coarsestIndex = static_cast<int>(PhiLevels.size() - 1);
		PhiLevels[coarsestIndex][0] = m_lowBoundary;
		PhiLevels[coarsestIndex][PhiLevels[coarsestIndex].size() - 1] = m_highBoundary;

		IterateGaussSeidel(coarsestIndex, errorMin, 15);
	}



	void PoissonSolver::Prolong(int lvl)
	{
		const auto& Phisrc = PhiLevels[lvl];
		auto& Phidst = PhiLevels[lvl - 1];
		const auto& source = SourceLevels[lvl - 1];
		const double drift = driftByLevel[lvl - 1];
		assert(2 * (Phisrc.size() - 1) == Phidst.size() - 1);

		Phidst[0] += Phisrc[0];
		for (size_t i = 1; i < Phisrc.size(); ++i)
		{
			const size_t twoi = 2 * i;

			// Correct the shared nodes, then solve the intervening equation.
			// Its neighbor weights (1 +/- drift)/2 interpolate linearly in r.
			Phidst[twoi] += Phisrc[i];
			Phidst[twoi - 1] += 0.5 * Residual(Phidst, source, twoi - 1, drift);
		}
	}


	void PoissonSolver::Restrict(int lvl)
	{
		const int lvlm1 = lvl - 1;
		const std::vector<double>& Phisrc = PhiLevels[lvlm1];
		const std::vector<double>& Sourcesrc = SourceLevels[lvlm1];
		std::vector<double>& Phidst = PhiLevels[lvl];
		std::vector<double>& Sourcedst = SourceLevels[lvl];

		assert(2 * (Phidst.size() - 1) == Phisrc.size() - 1);
		assert(2 * (Sourcedst.size() - 1) == Sourcesrc.size() - 1);

		for (int i = 0; i < Phidst.size(); ++i)
			Phidst[i] = 0;

		// Eliminate the odd nodes from the fine error equations and normalize
		// the coarse diagonal to 2. At zero drift this gives [1, 2, 1].
		const double drift = driftByLevel[lvlm1];
		const double scale = 1. / (1. + drift * drift);
		const size_t lim = Sourcedst.size() - 1;
		double left = Residual(Phisrc, Sourcesrc, 1, drift);
		for (size_t i = 1; i < lim; ++i)
		{
			const size_t j = 2 * i;
			const double center = Residual(Phisrc, Sourcesrc, j, drift);
			const double right = Residual(Phisrc, Sourcesrc, j + 1, drift);
			Sourcedst[i] = scale * ((1. + drift) * left + 2. * center + (1. - drift) * right);
			left = right;
		}

		Sourcedst[0] = Sourcedst[lim] = 0; // no residual at boundaries, we know the solution exactly
	}




	void PoissonSolver::Ascend(int fromLevel, int toLevel, double errorMin, int iterno)
	{
		for (int i = fromLevel; i < toLevel;)
		{
			IterateGaussSeidel(i, errorMin, iterno);
			Restrict(++i);
		}

		IterateGaussSeidel(toLevel, errorMin, iterno);
	}

	double PoissonSolver::Descend(int fromLevel, int toLevel, double errorMin, int iterno)
	{
		double err = 1E10;
		for (int i = fromLevel; i > toLevel;)
		{
			const int im1 = i - 1;
			Prolong(i);

			err = IterateGaussSeidel(im1, errorMin, iterno);
			i = im1;
		}

		return err;
	}


	void PoissonSolver::Ascend(int toLevel, double errorMin, int iterno)
	{
		Ascend(0, toLevel, errorMin, iterno);
	}

	double PoissonSolver::Descend(int fromLevel, double errorMin, int iterno)
	{
		return Descend(fromLevel, 0, errorMin, iterno);
	}


	void PoissonSolver::FillR(std::vector<double>& R, double firstR, double lastR)
	{
		const size_t size = static_cast<int>(R.size());

		assert(size >= 3);

		const size_t N = size - 1;

		for (size_t i = 0; i < size; ++i)
			R[i] = (firstR * (N - i) + lastR * i) / N;
	}

	void PoissonSolver::FillRNonuniformR(std::vector<double>& R, double lastR, double deltaGrid)
	{
		const int size = static_cast<int>(R.size());

		assert(size >= 3);

		const int N = size - 1;
		const double Rp = lastR / std::expm1(N * deltaGrid);

		for (int i = 0; i < size; ++i)
			R[i] = Rp * std::expm1(i * deltaGrid);
	}

}


