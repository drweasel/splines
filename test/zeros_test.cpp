#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cstdio>
#include <memory>

#include "NaturalSpline.h"

TEST_CASE("zeros_test.NaturalSpline")
{
    auto x = std::make_unique< double[] >(10);
    auto y = std::make_unique< double[] >(10);

    int i = 0;
    for (double xi : Lerp< double >(-5., +5., 10))
        x[i++] = xi;

    y[0] = 0.0;
    y[1] = 1.0;
    y[2] = 1.5;
    y[3] = -2.0;
    y[4] = 0.5;
    y[5] = -1.0;
    y[6] = 1.;
    y[7] = 0.5;
    y[8] = 0.1;
    y[9] = 0.0;

    auto spline = NaturalSpline< double >::Interpolate(x.get(), y.get(), 10, 3);
    auto Dspline = spline.Diff(1);

    FILE* F = fopen("spline.csv", "w");
    if (F)
    {
        for (double xi : Lerp< double >(-5., +5., 100))
            fprintf(F, "%g %g %g\n", xi, spline(xi), Dspline(xi));
        fclose(F);
    }

    CHECK_FALSE(spline.IsMonotonic());
    CHECK(spline.IsMonotonic(-5, -3.15));
    CHECK(spline.IsMonotonic(-3.1, -1.65));
    CHECK_FALSE(spline.IsMonotonic(-5, -1.65));
    CHECK(spline.IsMonotonic(-1.55, -0.5));
    CHECK_FALSE(spline.IsMonotonic(-1.55, 0.5));

    double zeros[3];

    CHECK(Dspline.RealRoots(0, zeros) == 0);
    CHECK(Dspline.RealRoots(1, zeros) == 1);
    CHECK(zeros[0] == Catch::Approx(-3.12389).margin(1e-4));
    CHECK(Dspline.RealRoots(2, zeros) == 0);
    CHECK(Dspline.RealRoots(3, zeros) == 1);
    CHECK(zeros[0] == Catch::Approx(-1.64096).margin(1e-4));
    CHECK(Dspline.RealRoots(4, zeros) == 1);
    CHECK(zeros[0] == Catch::Approx(-0.468429).margin(1e-4));
    CHECK(Dspline.RealRoots(5, zeros) == 1);
    CHECK(zeros[0] == Catch::Approx(0.57857).margin(1e-4));
    CHECK(Dspline.RealRoots(6, zeros) == 1);
    CHECK(zeros[0] == Catch::Approx(1.94933).margin(1e-4));
    CHECK(Dspline.RealRoots(7, zeros) == 0);
    CHECK(Dspline.RealRoots(8, zeros) == 0);

#if 0
	for (int k=0; k<spline.GetNumSegments(); ++k)
	{
		double zeros[3];
		int nz = Dspline.RealRoots(k,zeros);
		printf("segment %i: %i real roots:",k,nz);
		for (int j=0; j<nz; ++j)
			printf(" %g (->%g)", zeros[j], Dspline(zeros[j]));
		printf("\n");
	}
#endif
}

// vim: fenc=utf-8 et:
