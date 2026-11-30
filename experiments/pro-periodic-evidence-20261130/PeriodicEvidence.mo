within;
package PeriodicEvidence
  model ModulatedSpring "Prescribed stiffness; its actuator supplies pumpPower"
    extends Modelica.Mechanics.Translational.Interfaces.PartialCompliant;
    parameter Modelica.Units.SI.TranslationalSpringConstant k0=1;
    parameter Real h=0.4 "Fractional stiffness modulation";
    parameter Modelica.Units.SI.AngularVelocity omega=1;
    Modelica.Units.SI.TranslationalSpringConstant k;
    Modelica.Units.SI.Energy energy;
    Modelica.Units.SI.Power pumpPower;
  equation
    k=k0*(1+h*cos(2*omega*time));
    f=k*s_rel;
    energy=0.5*k*s_rel^2;
    pumpPower=-k0*h*omega*sin(2*omega*time)*s_rel^2;
  end ModulatedSpring;

  model Mechanical "Positive stiffness and damping; periodic coefficients"
    parameter Real modDepth=0.4;
    parameter Modelica.Units.SI.Position x0=1;
    parameter Modelica.Units.SI.Velocity v0=0;
    Modelica.Mechanics.Translational.Components.Fixed ground;
    Modelica.Mechanics.Translational.Components.Mass mass(
      m=1, s(start=x0, fixed=true), v(start=v0, fixed=true));
    Modelica.Mechanics.Translational.Components.Damper damper(d=0.1);
    ModulatedSpring spring(h=modDepth);
    output Modelica.Units.SI.Position x=mass.s;
    output Modelica.Units.SI.Velocity v=mass.v;
  equation
    connect(ground.flange, spring.flange_a);
    connect(ground.flange, damper.flange_a);
    connect(spring.flange_b, mass.flange_a);
    connect(damper.flange_b, mass.flange_a);
  end Mechanical;

  model Calorimetric "Same mechanical assembly with native damper heat routing"
    extends Mechanical(damper(useHeatPort=true));
    Modelica.Thermal.HeatTransfer.Components.HeatCapacitor heat(
      C=1, T(start=300, fixed=true));
    Modelica.Units.SI.Energy supplied(start=0, fixed=true);
    output Modelica.Units.SI.Energy mechanicalEnergy=
      0.5*mass.m*v^2+spring.energy;
    output Modelica.Units.SI.Energy heatGain=heat.C*(heat.T-300);
    output Modelica.Units.SI.Energy balanceResidual=mechanicalEnergy+heatGain
      -(0.5*mass.m*v0^2+0.5*spring.k0*(1+modDepth)*x0^2)-supplied;
  equation
    connect(damper.heatPort, heat.port);
    der(supplied)=spring.pumpPower;
  end Calorimetric;

  model ThermalTail "Fast and slow native thermal modes plus a periodic observation"
    Modelica.Thermal.HeatTransfer.Components.HeatCapacitor fast(
      C=1, T(start=301, fixed=true));
    Modelica.Thermal.HeatTransfer.Components.HeatCapacitor slow(
      C=1e6, T(start=301, fixed=true));
    Modelica.Thermal.HeatTransfer.Components.ThermalConductor gf(G=1), gs(G=1);
    Modelica.Thermal.HeatTransfer.Sources.FixedTemperature ambient(T=300);
    output Real fastExcess(unit="K")=fast.T-300;
    output Real slowExcess(unit="K")=slow.T-300;
    output Real carrier=sin(2*Modelica.Constants.pi*time)
      +0.4*sin(4*Modelica.Constants.pi*time);
  equation
    connect(fast.port, gf.port_a);
    connect(gf.port_b, ambient.port);
    connect(slow.port, gs.port_a);
    connect(gs.port_b, ambient.port);
  end ThermalTail;
end PeriodicEvidence;
