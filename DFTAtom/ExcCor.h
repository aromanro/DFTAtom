#pragma once
#define _USE_MATH_DEFINES
#include <math.h>

#include <vector>

#include "ExcCorBase.h"

namespace DFT {

	// see https://aip.scitation.org/doi/10.1063/1.4958669
	class ChachiyoExchCorParam
	{
	public:
		static constexpr double b = 20.4562557;
		static constexpr double b1 = 27.4203609;
		static constexpr double u = b;
		static constexpr double u1 = b1;
	};

	// see https://aip.scitation.org/doi/10.1063/1.4964758
	// Karasiev changes only the 1/rs coefficients, leaving b and b1 on 1/rs^2.
	class ChachiyoExchCorImprovedParam : public ChachiyoExchCorParam
	{
	public:
		static constexpr double u = 21.7392245;
		static constexpr double u1 = 28.3559732;
	};

	template<class Params> class ChachiyoExchCor : public ExcCorBase
	{
	protected:
		static constexpr double a = (M_LN2 - 1.) / (2. * M_PI * M_PI);
		static constexpr double b = Params::b;

		static constexpr double a1 = (M_LN2 - 1.) / (4. * M_PI * M_PI);
		static constexpr double b1 = Params::b1;

		static constexpr double fourM_PI = 4. * M_PI;
		static constexpr double threeDivM_PI = 3. / M_PI;

	public:
		static std::vector<double> Vexc(const std::vector<double>& n)
		{
			static const double	X1 = pow(3. / (2. * M_PI), 2. / 3.);  // Exchange energy coefficient

			std::vector<double> res;
			res.reserve(n.size());

			for (const double density : n)
			{
				const double ro = CheckedDensity(density);
				if (ro < 1E-18)
				{
					res.emplace_back(0.);
					continue;
				}

				const double rs = pow(3. / (fourM_PI * ro), 1. / 3.);
				const double uprs = Params::u / rs;
				const double bprs2 = b / rs / rs;

				res.emplace_back(-X1 / rs // exchange
					// correlation
					+ a * log(1. + uprs + bprs2)
					+ a / (1. + uprs + bprs2) * (uprs + 2. * bprs2) / 3.);
			}

			return res;
		}


		static std::vector<double> eexcDif(const std::vector<double>& n)
		{
			static const double X1 = 0.25 * pow(3. / (2. * M_PI), 2. / 3.);  // Exchange energy coefficient

			std::vector<double> res;
			res.reserve(n.size());

			for (const double density : n)
			{
				const double ro = CheckedDensity(density);
				if (ro < 1E-18)
				{
					res.emplace_back(0.);
					continue;
				}

				const double rs = pow(3. / (fourM_PI * ro), 1. / 3.);				
				const double uprs = Params::u / rs;
				const double bprs2 = b / rs / rs;

				res.emplace_back(X1 / rs // exchange
					// correlation
				    - a / (1. + uprs + bprs2) * (uprs + 2. * bprs2) / 3.);
			}

			return res;
		}
	};

}
