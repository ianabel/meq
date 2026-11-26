
/*
 * THE THROAT IS ONE SMOOTH MAXIMUM, READ ON THE SUPPORT'S SIDE (the user,
 * 2026-11-26): q~ is two-valued across the box's fitted ends, each side
 * interpolated from its own q* (GradShafranovSolver::throatSides()), and the
 * band reads a throat node's B from the support's side. So near a throat
 * whose B is the line's peak -- status bit MirrorMaximumOffThroat clear --
 * B is B_max ( 1 - a x^2 ), not B_max ( 1 - a |x| ): its slope at the
 * throat node, relative to B_max over the half's length, falls under h, and
 * within the last tenth of each half B has exactly one local maximum.
 * mirror-rotating at k = 2, levels 1 to 3, five lines at 257 nodes; the
 * slope by the three-point one-sided difference in s at the node.
 */
BOOST_AUTO_TEST_CASE( eachThroatIsOneSmoothMaximum )
{
	makeMirrorMesh();
	std::printf( "\n  THE THROATS: |dB/ds|/B_max at the throat node, and the local maxima in the last tenth of "
	             "each half\n" );
	std::vector<std::vector<double>> slopes;
	for ( int level = 1; level <= 3; ++level )
	{
		std::string const prefix = "throat-l" + std::to_string( level );
		meq::RunOptions options;
		options.configPath = prefix + ".toml";
		options.configText = mirrorVariant( 2, level, prefix, "MirrorLineCount = 5\nMirrorNodeCount = 257\n" );
		options.meshReady = true;
		options.version = "MirrorGeometry";
		options.mirrorDecisions.lines = { 0.05, 0.275, 0.5, 0.725, 0.95 };
		options.mirrorDecisions.nodes = 257;
		meq::Run run( options );
		BOOST_TEST_REQUIRE( run.prepare() == 0 );
		BOOST_TEST_REQUIRE( run.solve() == 0, prefix << " did not solve" );
		std::shared_ptr<meq::EquilibriumSnapshot const> const snapshot = run.snapshot();
		BOOST_TEST_REQUIRE( snapshot->mirror );
		meq::MirrorGeometry const &family = *snapshot->mirror;
		std::vector<double> const &s = family.s;
		std::size_t const n = s.size();
		BOOST_TEST_REQUIRE( n == 257u );
		std::vector<double> levelSlopes;
		std::printf( "    level %d:", level );
		for ( meq::MirrorFieldLine const &line : family.lines )
		{
			if ( line.status & meq::MirrorMaximumOffThroat )
			{
				std::printf( " [off-throat]" );
				levelSlopes.push_back( -1.0 );
				levelSlopes.push_back( -1.0 );
				continue;
			}
			std::vector<double> const &b = line.field;
			double const peak = *std::max_element( b.begin(), b.end() );
			auto slopeAt = [ & ]( std::size_t i0, std::size_t i1, std::size_t i2 )
			{
				double const x0 = s[ i0 ], x1 = s[ i1 ], x2 = s[ i2 ];
				return b[ i0 ]*( 2.0*x0 - x1 - x2 )/( ( x0 - x1 )*( x0 - x2 ) )
				       + b[ i1 ]*( x0 - x2 )/( ( x1 - x0 )*( x1 - x2 ) )
				       + b[ i2 ]*( x0 - x1 )/( ( x2 - x0 )*( x2 - x1 ) );
			};
			for ( int end : { -1, 1 } )
			{
				double const slope = end < 0 ? slopeAt( 0, 1, 2 ) : slopeAt( n - 1, n - 2, n - 3 );
				levelSlopes.push_back( std::abs( slope )/peak );
				int maxima = 0;
				for ( std::size_t k = 0; k < n; ++k )
				{
					if ( end*s[ k ] < 0.9 )
						continue;
					bool const left = k == 0 || b[ k ] >= b[ k - 1 ];
					bool const right = k + 1 == n || b[ k ] >= b[ k + 1 ];
					maxima += left && right ? 1 : 0;
				}
				std::printf( " %.2e/%d", std::abs( slope )/peak, maxima );
				BOOST_TEST( maxima == 1, "level " << level << ", psi_N " << line.normalisedFlux << ", the "
				            << ( end < 0 ? "lower" : "upper" ) << " throat: B has " << maxima
				            << " local maxima in the last tenth of the half, where a smooth peak has one" );
			}
		}
		std::printf( "\n" );
		slopes.push_back( levelSlopes );
	}
	std::fflush( stdout );
	for ( std::size_t i = 0; i < slopes.front().size(); ++i )
		if ( slopes.front()[ i ] >= 0.0 )
			BOOST_TEST( slopes.back()[ i ] < slopes.front()[ i ], "line-end " << i << ": |dB/ds|/B_max at the throat "
			            "reads " << slopes.front()[ i ] << " at level 1 and " << slopes.back()[ i ] << " at level 3" );
}
