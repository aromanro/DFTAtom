#pragma once

#define _USE_MATH_DEFINES
#include <math.h>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace DFT
{

	class ExcCorBase
	{
	protected:
		static constexpr double aThird = 1. / 3.;

		static double CheckedDensity(double density)
		{
			if (!std::isfinite(density))
				throw std::domain_error("Non-finite electron density in exchange-correlation calculation.");
			return std::max(0., density);
		}

		inline static double f(double zeta)
		{
			static const double mul = 1. / (2. * (pow(2., aThird) - 1.));
			const double zp = std::max(0., 1. + zeta);
			const double zm = std::max(0., 1. - zeta);

			return mul * (pow(zp, 4. * aThird) + pow(zm, 4. * aThird) - 2.); // eq 5 from NIST
		}

		inline static double df(double zeta)
		{
			static const double mul = 2. / (3. * (pow(2., aThird) - 1.));
			const double zp = std::max(0., 1. + zeta);
			const double zm = std::max(0., 1. - zeta);

			return mul * (std::cbrt(zp) - std::cbrt(zm)); // eq 5 from NIST
		}
	};

}

