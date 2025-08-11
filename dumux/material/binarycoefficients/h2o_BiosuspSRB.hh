/*****************************************************************************
 *   Copyright (C) 2009 by Andreas Lauser                                    *
 *   Institute for Modelling Hydraulic and Environmental Systems             *
 *   University of Stuttgart, Germany                                        *
 *   email: <givenname>.<name>@iws.uni-stuttgart.de                          *
 *                                                                           *
 *   This program is free software: you can redistribute it and/or modify    *
 *   it under the terms of the GNU General Public License as published by    *
 *   the Free Software Foundation, either version 2 of the License, or       *
 *   (at your option) any later version.                                     *
 *                                                                           *
 *   This program is distributed in the hope that it will be useful,         *
 *   but WITHOUT ANY WARRANTY; without even the implied warranty of          *
 *   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the           *
 *   GNU General Public License for more details.                            *
 *                                                                           *
 *   You should have received a copy of the GNU General Public License       *
 *   along with this program.  If not, see <http://www.gnu.org/licenses/>.   *
 *****************************************************************************/
/*!
 * \file
 *
 * \brief Binary coefficients for water and hydrogen.
 */
#ifndef DUMUX_BINARY_COEFF_H2O_BiosuspSRB_HH
#define DUMUX_BINARY_COEFF_H2O_BiosuspSRB_HH

#include <dumux/material/binarycoefficients/henryiapws.hh>
#include <dumux/material/binarycoefficients/fullermethod.hh>

#include <dumux/material/components/BiosuspSRB.hh>
#include <dumux/material/components/h2o.hh>

namespace Dumux
{
namespace BinaryCoeff
{

/*!
 * \brief Binary coefficients for water and hydrogen.
 */
class H2O_BiosuspSRB
{
public:
    /*!
     * \brief Henry coefficent \f$[N/m^2]\f$  for molecular hydrogen in liquid water.
     *
     * See:
     *
     * IAPWS: "Guideline on the Henry's Constant and Vapor-Liquid
     * Distribution Constant for Gases in H2O and D2O at High
     * Temperatures"
     * http://www.iapws.org/relguide/HenGuide.pdf
     */
    template <class Scalar>
    static Scalar henry(Scalar temperature)
    {
        const Scalar E = 1319.1205;
        const Scalar F = 14.1571;
        const Scalar G = -46.8361;
        const Scalar H = 33.2266;
        Scalar result = henryIAPWS(E, F, G, H, temperature);
        // return result;
        return 1e-12;
    };

    /*!
     * \brief Binary diffusion coefficent [m^2/s] for molecular hydrogen and water steam.
     *
     * \copybody fullerMethod()
     */
    template <class Scalar>
    static Scalar gasDiffCoeff(Scalar temperature, Scalar pressure)
    {
        // using H2S = Dumux::Components::H2S<Scalar>;
        // using H2O = Dumux::Components::SimpleH2O<Scalar>;

        // atomic diffusion volumes
        // const Scalar SigmaNu[2] = { 27.52 /* H2 */,  13.1 /* H2O */ };
        // // molar masses [g/mol]
        // const Scalar M[2] = { H2S::molarMass()*1e3, H2O::molarMass()*1e3 };

//        return fullerMethod(M, SigmaNu, temperature, pressure)/**1e7*/;
        return 0.0;
    };

    /*!
     * \brief Diffusion coefficent [m^2/s] for molecular nitrogen in liquid water.
     *
     * The empirical equations for estimating the diffusion coefficient in
     * infinite solution which are presented in Reid, 1987 all show a
     * linear dependency on temperature. We thus simply scale the
     * experimentally obtained diffusion coefficient of Ferrell and
     * Himmelblau by the temperature.
     *
     * See:
     *
     * R. Reid et al.: "The properties of Gases and Liquids", 4th edition,
     * pp. 599, McGraw-Hill, 1987
     *
     * R. Ferrell, D. Himmelblau: "Diffusion Coeffients of Nitrogen and
     * Oxygen in Water", Journal of Chemical Engineering and Data,
     * Vol. 12, No. 1, pp. 111-115, 1967
     */
    template <class Scalar>
    static Scalar liquidDiffCoeff(Scalar temperature, Scalar pressure)
    {
        // const Scalar Texp = 298; // [K]
        // const Scalar Dexp = 1.07e-9; // [m^2/s]
        // return Dexp * temperature/Texp;
        // //return 3e-9;
         return 0.0; // TODO is there anywhere in literature a meaningful biomass or cell diffusion coefficient?

    };
};

}
} // end namepace

#endif
