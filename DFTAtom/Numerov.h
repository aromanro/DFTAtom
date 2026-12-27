#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace DFT {

	class Potential
	{
	public:
		inline double operator()(size_t posIndex) const { return m_potentialValues[posIndex]; };

		std::vector<double> m_potentialValues;
	};


	class NumerovFunctionRegularGrid
	{
	public:
		NumerovFunctionRegularGrid(const Potential& pot, double /*delta*/, double /*Rmax*/, size_t /*numPoints*/) : m_pot(pot) {}

		inline double GetEffectivePotential(unsigned int l, double position, size_t posIndex) const
		{
			return m_pot(posIndex) + l * (l + 1.) / (position * position) * 0.5;
		}

		inline double operator()(unsigned int l, double E, double position, size_t posIndex) const
		{
			const double effectivePotential = GetEffectivePotential(l, position, posIndex);

			return  2. * (effectivePotential - E);
		}

		inline static double GetBoundaryValueFar(double position, double E)
		{
			return exp(-position * sqrt(2. * abs(E)));
		}

		inline static double GetBoundaryValueZero(double position, unsigned int l)
		{
			return pow(position, static_cast<double>(l) + 1.);
		}

		inline static double GetMaxRadiusIndex(double E, size_t maxIndex, double stepSize)
		{
			return std::min(GetMaxRadius(E, maxIndex) / stepSize, static_cast<double>(maxIndex));
		}

		inline static double GetDerivativeStep(int /*posIndex*/, double h)
		{
			return h;
		}

		inline static double GetMaxRadius(double E, size_t /*maxIndex*/)
		{
			return 200. / sqrt(2. * abs(E));
		}

		inline static double GetWavefunctionValue(size_t /*posIndex*/, double value)
		{
			return value;
		}

		inline static bool IsUniform()
		{
			return true;
		}

	protected:
		const Potential& m_pot;
	};


	class NumerovFunctionNonUniformGrid
	{
	public:
		NumerovFunctionNonUniformGrid(const Potential& pot, double delta, double Rmax, size_t numPoints)
			: m_pot(pot), m_delta(delta)
		{
			Rp = Rmax / (exp((static_cast<double>(numPoints) - 1.) * delta) - 1.);
			const double Rp2 = Rp * Rp;

			twodelta = 2. * m_delta;
			const double delta2 = m_delta * m_delta;

			Rp2delta2 = Rp2 * delta2;
			delta2p4 = delta2 * 0.25;
		}

		inline double GetEffectivePotential(unsigned int l, double position, size_t posIndex) const
		{
			position = GetPosition(posIndex); // the passed value is ignored, use the real one

			return m_pot(posIndex) + l * (l + 1.) / (position * position) * 0.5;
		}

		inline double operator()(unsigned int l, double E, double position, size_t posIndex) const
		{
			const double effectivePotential = GetEffectivePotential(l, position, posIndex);

			return  2. * (effectivePotential - E) * Rp2delta2 * exp(posIndex * twodelta) + delta2p4;
		}

		inline double GetBoundaryValueFar(double position, double E) const
		{
			const double realPosition = GetPosition(static_cast<int>(position));

			return exp(-realPosition * sqrt(2. * abs(E)) - position * m_delta * 0.5);
		}

		inline double GetBoundaryValueZero(double position, unsigned int l) const
		{
			const int posInd = static_cast<int>(position);
			const double realPosition = GetPosition(posInd);

			return pow(realPosition, static_cast<double>(l) + 1) * exp(-position * m_delta * 0.5);
		}


		inline double GetMaxRadiusIndex(double E, size_t maxIndex, double /*stepSize*/) const
		{
			double val = GetBoundaryValueFar(static_cast<double>(maxIndex), E);
			if (val > MaxRadiusLimit) val = static_cast<double>(maxIndex);

			size_t minIndex = 1;
			while (maxIndex - minIndex > 1)
			{
				const size_t midIndex = (maxIndex + minIndex) / 2;
				val = GetBoundaryValueFar(static_cast<double>(midIndex), E);
				if (val < MaxRadiusLimit)
					maxIndex = midIndex;
				else
					minIndex = midIndex;
			}

			return static_cast<double>(maxIndex);
		}

		inline double GetMaxRadius(double E, size_t maxIndex) const
		{
			double val = GetBoundaryValueFar(static_cast<double>(maxIndex), E);
			if (val > MaxRadiusLimit)
			{
				const double position = Rp * (exp(static_cast<double>(maxIndex) * m_delta) - 1.);

				return position;
			}

			size_t minIndex = 1;
			while (maxIndex - minIndex > 1)
			{
				const size_t midIndex = (maxIndex + minIndex) / 2;
				val = GetBoundaryValueFar(static_cast<double>(midIndex), E);
				if (val < MaxRadiusLimit)
					maxIndex = midIndex;
				else
					minIndex = midIndex;
			}
			
			return Rp * (exp(static_cast<double>(maxIndex) * m_delta) - 1.);
		}

		inline double GetDerivativeStep(int posIndex, double h) const
		{
			return Rp * exp(posIndex * m_delta) * (1. - exp(-m_delta));
		}

		inline double GetWavefunctionValue(size_t posIndex, double value) const
		{
			return exp(static_cast<double>(posIndex) * m_delta * 0.5) * value;
		}

		inline double GetRp() const { return Rp; }
		inline double GetDelta() const { return m_delta; }

		inline static bool IsUniform()
		{
			return false;
		}

	private:
		inline double GetPosition(size_t posIndex) const
		{
			return Rp * (exp(static_cast<double>(posIndex) * m_delta) - 1.);
		}

		const Potential& m_pot;

		const double m_delta;

		double Rp;
		double twodelta;
		double delta2p4;
		double Rp2delta2;

		static constexpr double MaxRadiusLimit = 1E-200;
	};


	template<class NumerovFunction> class Numerov
	{
	public:
		Numerov(const Potential& pot, double delta = 0, double Rmax = 0, size_t numPoints = 0) : function(pot, delta, Rmax, numPoints) {}

		inline void SolveSchrodingerCountNodesFromNucleus(double endPoint, unsigned int l, double E, long int steps, long int nodesLimit, int& nodesCount)
		{
			steps = prepareGrid(endPoint, E, steps);

			double position = h;
			double solution = function.GetBoundaryValueZero(position, l);
			double funcVal = function(l, E, position, 1);
			double w = (1 - h2p12 * funcVal) * solution;
			double dw = initialDifference(l, E, steps, solution, funcVal);

			bool oldSgn = (solution > 0);
			nodesCount = 0;

			double effPotential = function.GetEffectivePotential(l, position, 1);
			bool firstClassicalReturnPoint = effPotential <= E;

			for (long int i = 2; i <= steps; ++i)
			{
				advance(w, dw, solution, funcVal);
				position = h * i;
				funcVal = function(l, E, position, i);
				solution = getU(w, funcVal);

				if (abs(solution) == std::numeric_limits<double>::infinity())
					return;				
				if (const bool newSgn = (solution > 0); newSgn != oldSgn)
				{
					++nodesCount;
					if (nodesCount > nodesLimit)
						return;

					oldSgn = newSgn;
				}

				// bail out if hitting the classical turning point
				effPotential = function.GetEffectivePotential(l, position, i);
				if (effPotential <= E)
					firstClassicalReturnPoint = true;
				else if (firstClassicalReturnPoint && effPotential > E)
					return;
			}
		}

		inline void SolveSchrodingerCountNodes(double startPoint, unsigned int l, double E, long int steps, long int nodesLimit, int& nodesCount)
		{
			steps = prepareGrid(startPoint, E, steps);

			double position = h * steps;
			double solution = function.GetBoundaryValueFar(position, E);

			double prevSol = solution;
			double funcVal = function(l, E, position, steps);
			const double wprev = (1 - h2p12 * funcVal) * solution;

			position = h * (steps - 1);
			solution = function.GetBoundaryValueFar(position, E);
			funcVal = function(l, E, position, static_cast<size_t>(steps) - 1);
			double w = (1 - h2p12 * funcVal) * solution;
			double dw = w - wprev;

			bool oldSgn = (solution > 0);
			nodesCount = 0;

			bool firstClassicalReturnPoint = false;
			for (long int i = steps - 2; i > 0; --i)
			{
				advance(w, dw, solution, funcVal);
				position = h * i;
				funcVal = function(l, E, position, i);
				prevSol = solution;

				solution = getU(w, funcVal);

				if (abs(solution) == std::numeric_limits<double>::infinity())
					return;

				if (const bool newSgn = (solution > 0); newSgn != oldSgn)
				{
					++nodesCount;
					if (nodesCount > nodesLimit)
						return;

					oldSgn = newSgn;
				}

				// bail out if hitting the classical turning point
				const double effPotential = function.GetEffectivePotential(l, position, i);
				if (effPotential <= E)
					firstClassicalReturnPoint = true;
				else if (firstClassicalReturnPoint && effPotential > E)
					return;
			}

			if (nodesCount <= nodesLimit)
			{
				solution = solution * (2 + h2 * funcVal) - prevSol;
				if ((solution > 0) != oldSgn)
					++nodesCount;
			}
		}

		inline double SolveSchrodingerSolutionInZero(double startPoint, unsigned int l, double E, long int steps)
		{
			steps = prepareGrid(startPoint, E, steps);

			double position = h * steps;
			double solution = function.GetBoundaryValueFar(position, E);

			double prevSol = solution;
			double funcVal = function(l, E, position, steps);
			const double wprev = (1 - h2p12 * funcVal) * solution;

			position = h * (steps - 1);
			solution = function.GetBoundaryValueFar(position, E);
			funcVal = function(l, E, position, static_cast<size_t>(steps) - 1);
			double w = (1 - h2p12 * funcVal) * solution;
			double dw = w - wprev;

			for (long int i = steps - 2; i > 0; --i)
			{
				advance(w, dw, solution, funcVal);
				position = h * i;
				funcVal = function(l, E, position, i);
				prevSol = solution;
				solution = getU(w, funcVal);
			}

			solution = solution * (2 + h2 * funcVal) - prevSol;

			return solution;
		}

		// Select the state by its radial nodes. At the outermost peak the
		// inward solution is positive. Each node reverses the sign of the
		// outward solution, and hence the sign of the slope mismatch.
		double FindEigenvalue(double endPoint, unsigned int l, int nodes, long steps,
			double lower, double upper, double tolerance)
		{
			if (!(lower < upper && tolerance > 0.) || nodes < 0)
				throw std::invalid_argument("Invalid orbital search interval, node count or tolerance.");

			// Far from the root, the node count takes precedence over the slope.
			const auto below = [nodes](const Match& trial) {
				if (trial.nodes != nodes) return trial.nodes < nodes;
				return nodes % 2 == 0 ? trial.mismatch > 0. : trial.mismatch < 0.;
			};

			auto low = shoot(endPoint, l, lower, steps, nullptr);
			auto high = shoot(endPoint, l, upper, steps, nullptr);
			if (low.nodes == nodes && low.mismatch == 0.) return lower;
			if (!below(low) || below(high))
				throw std::invalid_argument("Energy interval does not bracket the requested orbital.");

			while (upper - lower > tolerance)
			{
				const double mid = (lower + upper) * 0.5;
				if (mid == lower || mid == upper) break;
				const auto trial = shoot(endPoint, l, mid, steps, nullptr);
				if (below(trial))
				{
					lower = mid;
					low = trial;
				}
				else
				{
					upper = mid;
					high = trial;
				}
			}
			if (low.nodes != nodes || high.nodes != nodes)
				throw std::runtime_error("Could not isolate the requested orbital on this grid.");

			// Interpolate only between slopes evaluated at the same grid point.
			if (low.index != high.index) return (lower + upper) * 0.5;
			return lower + (upper - lower) * (low.mismatch / (low.mismatch - high.mismatch));
		}

		std::vector<double> SolveSchrodingerMatchSolutionCompletely(double startPoint, unsigned int l, double E, long steps, long& matchPoint)
		{
			// Leave the unused tail at zero on the original density grid.
			std::vector<double> wave;
			matchPoint = shoot(startPoint, l, E, steps, &wave).index;
			return wave;
		}

		NumerovFunction function;

	private:
		struct Match
		{
			long index;
			int nodes;
			double mismatch;
		};

		double initialDifference(unsigned int l, double E, long steps, double y1, double f1) const
		{
			const double g1 = h2p12 * f1;
			if (NumerovFunction::IsUniform() || l >= 2 || steps < 3)
				return (1. - g1) * y1;

			// For s and p states y(0) = 0 does not imply y''(0) = 0.
			// Extrapolate y''(0) from nodes 1, 2, 3 with weights 3,-3,1.
			// Substituting w_i = (1-g_i)y_i in the first two Numerov
			// equations and eliminating y_3 gives the regular y_2/y_1.
			const double g2 = h2p12 * function(l, E, 2 * h, 2);
			const double g3 = h2p12 * function(l, E, 3 * h, 3);
			const double ratio = (2. + 13. * g1 - (3. + 12. * g1) * g3)
				/ (1. + 2. * g2 - (3. + 12. * g2) * g3);
			// advance() will add the curvature at node 1 to this difference.
			return ((1. - g2) * ratio - 1. - 11. * g1) * y1;
		}

		// Trial energies need only the three samples around the match. Store
		// the full solution only for the final sweep at the selected energy.
		Match shoot(double endPoint, unsigned int l, double E, long fullSteps, std::vector<double>* wave)
		{
			long steps = prepareGrid(endPoint, E, fullSteps);
			// A very stretched mesh can reach 1 - h^2 f/12 <= 0 before
			// the amplitude cutoff. Omit those unresolved tail intervals
			// to avoid spurious sign changes in a decaying bound state.
			if (!NumerovFunction::IsUniform() && E < 0.)
			{
				while (steps > 2 && h2p12 * function(l, E, h * steps, steps) >= 1.)
					--steps;
			}
			if (steps < 3 && !wave)
				throw std::invalid_argument("Derivative matching needs at least three intervals.");
			if (wave) wave->assign(fullSteps + 1, 0.);

			// Inward sweep. Keep the samples on both sides of the outermost
			// maximum, before overwriting any of them with the outward sweep.
			double right = function.GetBoundaryValueFar(h * steps, E);
			const double wprev = (1. - h2p12 * function(l, E, h * steps, steps)) * right;
			long m = steps - 1;
			double inward = function.GetBoundaryValueFar(h * m, E);
			double funcVal = function(l, E, h * m, m);
			double w = (1. - h2p12 * funcVal) * inward;
			double dw = w - wprev;
			if (wave) (*wave)[steps] = right;

			double left = 0.;
			const bool uniformJoin = wave && NumerovFunction::IsUniform();
			while (m > 1)
			{
				advance(w, dw, inward, funcVal);
				funcVal = function(l, E, h * (m - 1), m - 1);
				left = getU(w, funcVal);
				// Keep the trial stencil away from node 1. Its centrifugal
				// Numerov denominator can be nearly zero for f states.
				if (left < inward || std::abs(left) > 1E15 || m <= (uniformJoin ? 2 : 3))
					break;
				if (wave) (*wave)[m] = inward;
				right = inward;
				inward = left;
				--m;
			}
			// Retain the original two-interval fallback and uniform-grid join.
			if (steps == 2)
			{
				m = steps;
				inward = right;
			}
			else if (uniformJoin && (left < inward || std::abs(left) > 1E15))
			{
				(*wave)[m] = inward;
				inward = left;
				--m;
			}

			double solution = function.GetBoundaryValueZero(h, l);
			funcVal = function(l, E, h, 1);
			w = (1 - h2p12 * funcVal) * solution;
			dw = initialDifference(l, E, steps, solution, funcVal);
			if (wave) (*wave)[1] = solution;

			int nodes = 0;
			bool positive = true;
			double previous = 0.;
			for (long i = 2; i <= m; ++i)
			{
				previous = solution;
				advance(w, dw, solution, funcVal);
				funcVal = function(l, E, h * i, i);
				solution = getU(w, funcVal);
				if (wave) (*wave)[i] = solution;
				if (solution != 0. && (solution > 0.) != positive)
				{
					++nodes;
					positive = !positive;
				}
			}

			if (wave)
			{
				const double factor = solution / inward;
				if (!std::isfinite(factor))
					throw std::domain_error("Invalid wavefunction scale at the matching point.");
				for (long i = m + 1; i <= steps; ++i)
					(*wave)[i] *= factor;
				return {m, nodes, 0.};
			}

			// Both branches use the same uniform coordinate. In u = exp(delta*x/2)*y
			// the extra term in du/dr cancels once the amplitudes match. Compare
			// centered slopes by cross multiplication to avoid poles at nodes.
			advance(w, dw, solution, funcVal);
			const double next = getU(w, function(l, E, h * (m + 1), m + 1));
			const double mismatch = ((next - previous) * inward - (right - left) * solution) / (2. * h);
			if (!std::isfinite(mismatch) || !(inward > 0.))
				throw std::domain_error("Invalid Numerov solution at the matching point.");
			return {m, nodes, mismatch};
		}

		// The potential and the density use the original grid. Truncation can
		// discard whole intervals, but must never rescale the retained ones.
		inline long int prepareGrid(double endPoint, double E, long int steps)
		{
			if (steps < 2)
				throw std::invalid_argument("Numerov integration needs at least two intervals.");

			if (NumerovFunction::IsUniform())
			{
				h = endPoint / steps;
				const double cutoff = E == 0. ? endPoint : function.GetMaxRadius(E, steps);
				if (cutoff < endPoint)
					steps = static_cast<long int>(cutoff / h);
			}
			else
			{
				h = 1.;
				steps = static_cast<long int>(std::min(endPoint, function.GetMaxRadiusIndex(E, steps, h)));
			}

			// The inward recurrence needs two nonzero radii for its boundary values.
			if (steps < 2)
				throw std::invalid_argument("Grid too coarse for the Numerov integration cutoff.");
			h2 = h * h;
			h2p12 = h2 / 12.;
			return steps;
		}

		// Carry the first difference in the direction of the sweep. Adding
		// the small curvature term to dw preserves precision on fine grids.
		inline void advance(double& w, double& dw, double solution, double funcVal) const
		{
			dw += h2 * solution * funcVal;
			w += dw;
		}

		// 2.13
		inline double getU(double w, double funcVal) const
		{
			return w / (1. - h2p12 * funcVal);
		}

		double h = 1.;
		double h2 = 1.;
		double h2p12 = 1./12.;
	};

}


