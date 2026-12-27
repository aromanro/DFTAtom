#pragma once

namespace DFT::GridDefaults
{
	// The mesh shape depends on 2^Levels * Delta. Halve Delta when
	// adding a level to refine the same radial distribution.
	inline constexpr int Levels = 12;
	inline constexpr double MaxR = 28.;
	inline constexpr double Delta = 0.0024;
}
