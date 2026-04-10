#include <cmath>
#include <stdio.h>

// Some constants
constexpr double const eVsqkm_to_GeV_over4 = 1e-9 / 1.97327e-7 * 1e3 / 4;
constexpr double const YerhoE2a = 1.52588e-4;

// Probability_Matter_LBL calculates all nine oscillation probabilities including
// the matter effect in an optimized, fast, and efficient way. The precision can
// be controlled with N_Newton. For many applications N_Newton=0 may be enough,
// but many years of DUNE or HK-LBL may require N_Newton=1. This code may be
// suitable for atmospheric neutrinos. The code is standalone.
//
// Inputs:
//   mixing angles (usual parameterization)
//   phase (usual parameterization) make Dmsq31 positive/negative for the NO/IO
//   Delta msq's (eV^2)
//   L (km)
//   E (GeV) positive for neutrinos, negative for antineutrinos
//   rho (g/cc)
//   Ye: electron fraction, typically around 0.5
//   N_Newton: number of Newton's method iterations to do. should be zero, one, two (or higher); if negative, use exact expression
// Outputs:
//   probs_returned is all nine oscillation probabilities: e.g. probs_returned[1][0] is mu->e
void Probability_Matter_LBL(double s12sq, double s13sq, double s23sq, double delta, double Dmsq21, double Dmsq31, double L, double E, double rho, double Ye, int N_Newton, double (*probs_returned)[3][3])
{
	// --------------------------------------------------------------------- //
	// Cache: quantities that depend on mixing angles + Dmsq21, Dmsq31 only  //
	// (not on E, L, rho, Ye). Avoids recomputing trig/sqrt on repeated calls//
	// with the same oscillation parameters.                                  //
	// --------------------------------------------------------------------- //
	static double cm_s12sq = -1, cm_s13sq = -1, cm_s23sq = -1, cm_delta = -1;
	static double cm_Dmsq21 = -1, cm_Dmsq31 = -1;
	static double cm_Ue2sq, cm_Ue3sq, cm_Um2sq, cm_Um3sq;
	static double cm_Jmatter_pre;   // = 8 * Jrr * c13sq * sind (before PiDlambdaInv)
	static double cm_Dmsqee, cm_A_vac, cm_See, cm_Tmm_0, cm_Tee;
	static double cm_Smm_vac;       // = A_vac - Dmsq21*Um2sq - Dmsq31*Um3sq
	static double cm_SeeSmmA;       // = See - Dmsq21*Um2sq - Dmsq31*Um3sq (= See + Smm_vac - A_vac)
	static double cm_Tmm_vac;       // = Tmm_0 * (1 - Um3sq - Um2sq)
	static double cm_Dmsq_factor;   // = Dmsq21 * Dmsq31 * (Dmsq31 - Dmsq21)

	double Ue2sq, Ue3sq, Um2sq, Um3sq, Jmatter_pre;
	double Dmsqee, A_vac, See, Tmm_0, Tee, Smm_vac, SeeSmmA, Tmm_vac, Dmsq_factor;

	if (s12sq != cm_s12sq || s13sq != cm_s13sq || s23sq != cm_s23sq || delta != cm_delta
	    || Dmsq21 != cm_Dmsq21 || Dmsq31 != cm_Dmsq31)
	{
		double c13sq = 1 - s13sq;
		Ue2sq = c13sq * s12sq;
		Ue3sq = s13sq;
		Um3sq = c13sq * s23sq;
		double Ut2sq_tmp = s13sq * s12sq * s23sq;
		double Um2sq_tmp = (1 - s12sq) * (1 - s23sq);
		double Jrr = sqrt(Um2sq_tmp * Ut2sq_tmp);
		double sind = sin(delta), cosd = cos(delta);
		Um2sq = Um2sq_tmp + Ut2sq_tmp - 2 * Jrr * cosd;
		Jmatter_pre = 8 * Jrr * c13sq * sind;
		Dmsqee = Dmsq31 - s12sq * Dmsq21;
		A_vac = Dmsq21 + Dmsq31;
		See = A_vac - Dmsq21 * Ue2sq - Dmsq31 * Ue3sq;
		Tmm_0 = Dmsq21 * Dmsq31;
		Tee = Tmm_0 * (1 - Ue3sq - Ue2sq);
		Smm_vac = A_vac - Dmsq21 * Um2sq - Dmsq31 * Um3sq;
		SeeSmmA = See + Smm_vac - A_vac;  // = See - Dmsq21*Um2sq - Dmsq31*Um3sq
		Tmm_vac = Tmm_0 * (1 - Um3sq - Um2sq);
		Dmsq_factor = Dmsq21 * Dmsq31 * (Dmsq31 - Dmsq21);

		cm_s12sq = s12sq; cm_s13sq = s13sq; cm_s23sq = s23sq; cm_delta = delta;
		cm_Dmsq21 = Dmsq21; cm_Dmsq31 = Dmsq31;
		cm_Ue2sq = Ue2sq; cm_Ue3sq = Ue3sq; cm_Um2sq = Um2sq; cm_Um3sq = Um3sq;
		cm_Jmatter_pre = Jmatter_pre; cm_Dmsqee = Dmsqee;
		cm_A_vac = A_vac; cm_See = See; cm_Tmm_0 = Tmm_0; cm_Tee = Tee;
		cm_Smm_vac = Smm_vac; cm_SeeSmmA = SeeSmmA;
		cm_Tmm_vac = Tmm_vac; cm_Dmsq_factor = Dmsq_factor;
	}
	else
	{
		Ue2sq = cm_Ue2sq; Ue3sq = cm_Ue3sq; Um2sq = cm_Um2sq; Um3sq = cm_Um3sq;
		Jmatter_pre = cm_Jmatter_pre; Dmsqee = cm_Dmsqee;
		A_vac = cm_A_vac; See = cm_See; Tmm_0 = cm_Tmm_0; Tee = cm_Tee;
		Smm_vac = cm_Smm_vac; SeeSmmA = cm_SeeSmmA;
		Tmm_vac = cm_Tmm_vac; Dmsq_factor = cm_Dmsq_factor;
	}

	// --------------------------------------------------------------------- //
	// E-dependent computation starts here                                    //
	// --------------------------------------------------------------------- //
	double Amatter = Ye * rho * E * YerhoE2a;
	double C = Amatter * Tee;
	double A = A_vac + Amatter;

	double lambda3;
	if (N_Newton < 0)
	{
		// ------------------------------------------- //
		// Get lambda3 from Cardano/ZS, exact          //
		// Lambda3 for both mass orderings             //
		// ------------------------------------------- //
		double B = Tmm_0 + Amatter * See;
		double rootAsqB = sqrt(A * A - 3. * B);
		double ss0 = acos((A * A * A - 4.5 * A * B + 13.5 * C) / (rootAsqB * rootAsqB * rootAsqB));
		if (Dmsq31 < 0.)
			ss0 = ss0 + 2. * M_PI; //  add 2Pi if Dmsq31 < 0 to get lambda3
		lambda3 = (A + 2. * rootAsqB * cos(ss0 / 3.)) / 3.;
	}
	else
	{
		// ---------------------------------- //
		// Get lambda3 from lambda+ of MP/DMP //
		// (avoids one division vs. xmat = Amatter/Dmsqee form) //
		// ---------------------------------- //
		double dEe = Dmsqee - Amatter;
		lambda3 = Dmsq31 - 0.5 * dEe + 0.5 * sqrt(dEe * dEe + 4 * s13sq * Amatter * Dmsqee);

		// ---------------------------------------------------------------------------- //
		// Newton iterations to improve lambda3 arbitrarily, if needed, (B needed here) //
		// ---------------------------------------------------------------------------- //
		if (N_Newton > 0) {
			double B = Tmm_0 + Amatter * See;
			for (int i = 0; i < N_Newton; i++)
				lambda3 = (lambda3 * lambda3 * (lambda3 + lambda3 - A) + C) / (lambda3 * (2 * (lambda3 - A) + lambda3) + B); // this strange form prefers additions to multiplications
		}
	}

	// ------------------- //
	// Get  Delta lambda's //
	// ------------------- //
	double tmp = A - lambda3;
	double Dlambda21 = sqrt(tmp * tmp - 4 * C / lambda3);
	double lambda2 = 0.5 * (tmp + Dlambda21);
	double Dlambda32 = lambda3 - lambda2;
	double Dlambda31 = Dlambda32 + Dlambda21;

	// ----------------------- //
	// Use Rosetta for Veisq's //
	// ----------------------- //
	// denominators
	double PiDlambdaInv = 1 / (Dlambda31 * Dlambda32 * Dlambda21);
	double Xp3 = PiDlambdaInv * Dlambda21;
	double Xp2 = -PiDlambdaInv * Dlambda31;

	// numerators (precompute lambda^2 to avoid redundant multiplications)
	double l3sq = lambda3 * lambda3;
	double l2sq = lambda2 * lambda2;
	double Ue3sq_m = (l3sq - lambda3 * See + Tee) * Xp3;
	double Ue2sq_m = (l2sq - lambda2 * See + Tee) * Xp2;

	double Smm = Smm_vac + Amatter;
	double Tmm = Tmm_vac + Amatter * SeeSmmA;

	double Um3sq_m = (l3sq - lambda3 * Smm + Tmm) * Xp3;
	double Um2sq_m = (l2sq - lambda2 * Smm + Tmm) * Xp2;

	// ------------- //
	// Use NHS for J //
	// ------------- //
	double Jmatter = Jmatter_pre * Dmsq_factor * PiDlambdaInv;

	// ----------------------- //
	// Get all elements of Usq //
	// ----------------------- //
	double Ue1sq = 1 - Ue3sq_m - Ue2sq_m;
	double Um1sq = 1 - Um3sq_m - Um2sq_m;

	double Ut3sq = 1 - Um3sq_m - Ue3sq_m;
	double Ut2sq = 1 - Um2sq_m - Ue2sq_m;
	double Ut1sq = 1 - Um1sq - Ue1sq;

	// ----------------------- //
	// Get the kinematic terms //
	// ----------------------- //
	double Lover4E = eVsqkm_to_GeV_over4 * L / E;

	double D21 = Dlambda21 * Lover4E;
	double D32 = Dlambda32 * Lover4E;

	double sinD21 = sinf(D21);
	double sinD31 = sinf(D32 + D21);
	double sinD32 = sinf(D32);

	double triple_sin = sinD21 * sinD31 * sinD32;

	double sinsqD21_2 = 2 * sinD21 * sinD21;
	double sinsqD31_2 = 2 * sinD31 * sinD31;
	double sinsqD32_2 = 2 * sinD32 * sinD32;

	// ------------------------------------------------------------------- //
	// Calculate the three necessary probabilities, separating CPC and CPV //
	// ------------------------------------------------------------------- //
	double Pme_CPC = (Ut3sq - Um2sq_m * Ue1sq - Um1sq * Ue2sq_m) * sinsqD21_2
			+ (Ut2sq - Um3sq_m * Ue1sq - Um1sq * Ue3sq_m) * sinsqD31_2
			+ (Ut1sq - Um3sq_m * Ue2sq_m - Um2sq_m * Ue3sq_m) * sinsqD32_2;
	double Pme_CPV = -Jmatter * triple_sin;

	double Pmm = 1 - 2 * (Um2sq_m * Um1sq * sinsqD21_2
				 + Um3sq_m * Um1sq * sinsqD31_2
				 + Um3sq_m * Um2sq_m * sinsqD32_2);

	double Pee = 1 - 2 * (Ue2sq_m * Ue1sq * sinsqD21_2
				 + Ue3sq_m * Ue1sq * sinsqD31_2
				 + Ue3sq_m * Ue2sq_m * sinsqD32_2);

	// ---------------------------- //
	// Assign all the probabilities //
	// ---------------------------- //
	(*probs_returned)[0][0] = Pee;														// Pee
	(*probs_returned)[0][1] = Pme_CPC - Pme_CPV;										// Pem
	(*probs_returned)[0][2] = 1 - Pee - (*probs_returned)[0][1];  						// Pet

	(*probs_returned)[1][0] = Pme_CPC + Pme_CPV;										// Pme
	(*probs_returned)[1][1] = Pmm;														// Pmm
	(*probs_returned)[1][2] = 1 - (*probs_returned)[1][0] - Pmm;						// Pmt

	(*probs_returned)[2][0] = 1 - Pee - (*probs_returned)[1][0];						// Pte
	(*probs_returned)[2][1] = 1 - (*probs_returned)[0][1] - Pmm;						// Ptm
	(*probs_returned)[2][2] = 1 - (*probs_returned)[0][2] - (*probs_returned)[1][2];	// Ptt
}

void Probability_Vacuum_LBL(double s12sq, double s13sq, double s23sq, double delta, double Dmsq21, double Dmsq31, double L, double E, double (*probs_returned)[3][3])
{
	// --------------------------------------------------------------------- //
	// Cache: quantities that depend only on mixing angles (not E, L, Dmsqij)//
	// Avoids recomputing trig/sqrt on repeated calls with same angles.       //
	// --------------------------------------------------------------------- //
	static double cv_s12sq = -1, cv_s13sq = -1, cv_s23sq = -1, cv_delta = -1;
	static double cv_Ue2sq, cv_Ue3sq, cv_Um2sq, cv_Um3sq, cv_Jvac;
	static double cv_Ue1sq, cv_Um1sq, cv_Ut3sq, cv_Ut2sq, cv_Ut1sq;

	double Ue1sq, Ue2sq, Ue3sq, Um1sq, Um2sq, Um3sq, Ut1sq, Ut2sq, Ut3sq, Jvac;

	if (s12sq != cv_s12sq || s13sq != cv_s13sq || s23sq != cv_s23sq || delta != cv_delta)
	{
		double c13sq = 1 - s13sq;
		Ue3sq = s13sq;
		Ue2sq = c13sq * s12sq;
		Um3sq = c13sq * s23sq;
		double Ut2sq_tmp = s13sq * s12sq * s23sq;
		double Um2sq_tmp = (1 - s12sq) * (1 - s23sq);
		double Jrr = sqrt(Um2sq_tmp * Ut2sq_tmp);
		double sind = sin(delta), cosd = cos(delta);
		Um2sq = Um2sq_tmp + Ut2sq_tmp - 2 * Jrr * cosd;
		Jvac = 8 * Jrr * c13sq * sind;
		Ue1sq = 1 - Ue3sq - Ue2sq;
		Um1sq = 1 - Um3sq - Um2sq;
		Ut3sq = 1 - Um3sq - Ue3sq;
		Ut2sq = 1 - Um2sq - Ue2sq;
		Ut1sq = 1 - Um1sq - Ue1sq;

		cv_s12sq = s12sq; cv_s13sq = s13sq; cv_s23sq = s23sq; cv_delta = delta;
		cv_Ue2sq = Ue2sq; cv_Ue3sq = Ue3sq; cv_Um2sq = Um2sq; cv_Um3sq = Um3sq;
		cv_Jvac = Jvac; cv_Ue1sq = Ue1sq; cv_Um1sq = Um1sq;
		cv_Ut3sq = Ut3sq; cv_Ut2sq = Ut2sq; cv_Ut1sq = Ut1sq;
	}
	else
	{
		Ue2sq = cv_Ue2sq; Ue3sq = cv_Ue3sq; Um2sq = cv_Um2sq; Um3sq = cv_Um3sq;
		Jvac = cv_Jvac; Ue1sq = cv_Ue1sq; Um1sq = cv_Um1sq;
		Ut3sq = cv_Ut3sq; Ut2sq = cv_Ut2sq; Ut1sq = cv_Ut1sq;
	}

	// ----------------------- //
	// Get the kinematic terms //
	// ----------------------- //
	double Lover4E = eVsqkm_to_GeV_over4 * L / E;

	double D21 = Dmsq21 * Lover4E;
	double D31 = Dmsq31 * Lover4E;

	double sinD21 = sinf(D21);
	double sinD31 = sinf(D31);
	double sinD32 = sinf(D31-D21);

	double triple_sin = sinD21 * sinD31 * sinD32;

	double sinsqD21_2 = 2 * sinD21 * sinD21;
	double sinsqD31_2 = 2 * sinD31 * sinD31;
	double sinsqD32_2 = 2 * sinD32 * sinD32;

	// ------------------------------------------------------------------- //
	// Calculate the three necessary probabilities, separating CPC and CPV //
	// ------------------------------------------------------------------- //
	double Pme_CPC = (Ut3sq - Um2sq * Ue1sq - Um1sq * Ue2sq) * sinsqD21_2
			+ (Ut2sq - Um3sq * Ue1sq - Um1sq * Ue3sq) * sinsqD31_2
			+ (Ut1sq - Um3sq * Ue2sq - Um2sq * Ue3sq) * sinsqD32_2;

	double Pme_CPV = -Jvac * triple_sin;

	double Pmm = 1 - 2 * (Um2sq * Um1sq * sinsqD21_2
				 + Um3sq * Um1sq * sinsqD31_2
				 + Um3sq * Um2sq * sinsqD32_2);

	double Pee = 1 - 2 * (Ue2sq * Ue1sq * sinsqD21_2
				 + Ue3sq * Ue1sq * sinsqD31_2
				 + Ue3sq * Ue2sq * sinsqD32_2);

	// ---------------------------- //
	// Assign all the probabilities //
	// ---------------------------- //
	(*probs_returned)[0][0] = Pee;														// Pee
	(*probs_returned)[0][1] = Pme_CPC - Pme_CPV;										// Pem
	(*probs_returned)[0][2] = 1 - Pee - (*probs_returned)[0][1];  						// Pet

	(*probs_returned)[1][0] = Pme_CPC + Pme_CPV;										// Pme
	(*probs_returned)[1][1] = Pmm;														// Pmm
	(*probs_returned)[1][2] = 1 - (*probs_returned)[1][0] - Pmm;						// Pmt

	(*probs_returned)[2][0] = 1 - Pee - (*probs_returned)[1][0];						// Pte
	(*probs_returned)[2][1] = 1 - (*probs_returned)[0][1] - Pmm;						// Ptm
	(*probs_returned)[2][2] = 1 - (*probs_returned)[0][2] - (*probs_returned)[1][2];	// Ptt
}

int main()
{
	double L, E, rho, Ye, probs_returned[3][3];
	double s12sq, s13sq, s23sq, delta, Dmsq21, Dmsq31;
	int N_Newton;

	// ------------------------------- //
	// Set the experimental parameters //
	// ------------------------------- //
	L = 1300; // km
	E = 2.5; // GeV
	rho = 3; // g/cc
	Ye = 0.5;

	// --------------------------------------------------------------------- //
	// Set the number of Newton-Raphson iterations which sets the precision. //
	// 0 is close to the single precision limit and is better than DUNE/HK   //
	// in the high statistics regime. Increasing N_Newton to 1,2,... rapidly //
	// improves the precision at a modest computational cost                 //
	// --------------------------------------------------------------------- //
	N_Newton = 0;

	// ------------------------------------- //
	// Set the vacuum oscillation parameters //
	// ------------------------------------- //
	s12sq = 0.31;
	s13sq = 0.02;
	s23sq = 0.55;
	delta = 0.7 * M_PI;
	Dmsq21 = 7.5e-5; // eV^2
	Dmsq31 = 2.5e-3; // eV^2

	// ------------------------------------------ //
	// Calculate all 9 oscillations probabilities //
	// ------------------------------------------ //
	Probability_Matter_LBL(s12sq, s13sq, s23sq, delta, Dmsq21, Dmsq31, L, E, rho, Ye, N_Newton, &probs_returned);

	// --------------------------- //
	// Print out the probabilities //
	// --------------------------- //
	printf("L = %g E = %g rho = %g\n", L, E, rho);
	printf("Probabilities:\n");
	printf("alpha beta P(nu_alpha -> nu_beta)\n");
	for (int alpha = 0; alpha < 3; alpha++)
	{
		for (int beta = 0; beta < 3; beta++)
		{
			printf("%d %d %g\n", alpha, beta, probs_returned[alpha][beta]);
		} // beta, 3
	} // alpha, 3

}
