// Solve the Momentum equation

MRF.correctBoundaryVelocity(U);

const dimensionedScalar minPoro("minPoro", dimless, 1e-6);
const volScalarField poroSafe(max(poro, minPoro));

Kp = tensor::I
    * mu * sqr(1.0 - poro)
    * (
        150.0
        /
        (pow3(poroSafe) * sqr(pore_size))
    );

/*
   forAll(Kp, cellI)
   {
        Kp[cellI] = tensor::I;
        Kp[cellI].xx() = mu[cellI]/   sqr(pore_size);
        Kp[cellI].yy() = ...
        Kp[cellI].zz() = 0;    
   }
*/

Kp.correctBoundaryConditions();

const volScalarField KpIso(tr(Kp)/3.0);

tmp<fvVectorMatrix> tUEqn
(
    fvm::ddt(rho, U) + fvm::div(phi, U)
  + MRF.DDt(rho, U)
  + turbulence->divDevTau(U)
  + fvm::Sp(KpIso, U) + ((Kp - (tensor::I*KpIso)) & U)
 ==
    fvModels.source(rho, U)
);
fvVectorMatrix& UEqn = tUEqn.ref();

UEqn.relax();

fvConstraints.constrain(UEqn);

if (pimple.momentumPredictor())
{
    solve(UEqn == -fvc::grad(p));

    fvConstraints.constrain(U);
    K = 0.5*magSqr(U);
}
