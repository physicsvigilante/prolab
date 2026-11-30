within;
package ProNativeRound2
  // Original experimental models by Pro (GPT-6 Astra Pro), 2026-11-30.
  // These are not PhysLab production models or qualification fixtures.

  model TwoModeTail
    parameter Real tauFast=1;
    parameter Real tauSlow=1e6;
    Real fast(start=1, fixed=true);
    Real slow(start=1, fixed=true);
    output Real y=sin(2*Modelica.Constants.pi*time) + fast + slow;
  equation
    der(fast)=-fast/tauFast;
    der(slow)=-slow/tauSlow;
  end TwoModeTail;

  function stiffness
    input Real t;
    input Real h;
    output Real a;
  algorithm
    a := 1 + h*cos(2*t);
  end stiffness;

  model PeriodicOrbit
    // Nondimensional damped Mathieu-type oscillator, with exact orbit sin(t).
    parameter Real h=0.4;
    parameter Real damping=0.1;
    parameter Real dq0=0;
    parameter Real dv0=0;
    Real q(start=dq0, fixed=true);
    Real v(start=1+dv0, fixed=true);
    Real Phi[2,2](start=identity(2), each fixed=true);
    Real A[2,2];
    Real forcing;
    output Real usedH=h;
  equation
    A={{0,1},{-stiffness(time,h),-damping}};
    forcing=damping*cos(time) + h*cos(2*time)*sin(time);
    der(q)=v;
    der(v)=-stiffness(time,h)*q-damping*v+forcing;
    der(Phi)=A*Phi;
  end PeriodicOrbit;

  model ElectroThermalMotor
    import SI=Modelica.Units.SI;
    parameter SI.Voltage Vs=6;
    parameter SI.Resistance R0=1;
    parameter SI.Inductance L=0.1;
    parameter SI.ElectricalTorqueConstant k=0.1;
    parameter SI.Inertia J=0.02;
    parameter SI.RotationalDampingConstant b=0.01;
    parameter SI.HeatCapacity Cth=10;
    parameter SI.ThermalConductance G=0.5;
    parameter SI.Temperature Ta=300;
    parameter SI.LinearTemperatureCoefficient alpha=0.004;
    parameter SI.AngularVelocity w0=100;
    Modelica.Electrical.Analog.Sources.ConstantVoltage supply(V=Vs);
    Modelica.Electrical.Analog.Basic.Ground ground;
    Modelica.Electrical.Analog.Basic.Resistor winding(
      R=R0, T_ref=Ta, alpha=alpha, useHeatPort=true);
    Modelica.Electrical.Analog.Basic.Inductor coil(L=L, i(start=0,fixed=true));
    Modelica.Electrical.Analog.Basic.RotationalEMF motor(k=k,useSupport=true);
    Modelica.Mechanics.Rotational.Components.Inertia rotor(
      J=J,phi(start=0,fixed=true),w(start=w0,fixed=true));
    Modelica.Mechanics.Rotational.Components.Damper bearing(d=b,useHeatPort=true);
    Modelica.Mechanics.Rotational.Components.Fixed housing;
    Modelica.Thermal.HeatTransfer.Components.HeatCapacitor body(
      C=Cth,T(start=Ta,fixed=true));
    Modelica.Thermal.HeatTransfer.Components.ThermalConductor cooling(G=G);
    Modelica.Thermal.HeatTransfer.Sources.FixedTemperature ambient(T=Ta);
    output SI.Current current=coil.i;
    output SI.AngularVelocity speed=rotor.w;
    output SI.Temperature temperature=body.T;
    output SI.Energy stored=0.5*L*current^2+0.5*J*speed^2+Cth*(temperature-Ta);
    output SI.Power suppliedPower=-supply.v*supply.i;
    output SI.Power coolingPower=cooling.Q_flow;
    SI.Energy supplied(start=0,fixed=true);
    SI.Energy rejected(start=0,fixed=true);
    SI.Energy returned(start=0,fixed=true);
    output SI.Energy balanceResidual=stored-0.5*J*w0^2-supplied+rejected;
    output Real usedVs=Vs;
    output Real usedAlpha=alpha;
  equation
    connect(supply.p,winding.p);
    connect(winding.n,coil.p);
    connect(coil.n,motor.p);
    connect(motor.n,ground.p);
    connect(supply.n,ground.p);
    connect(motor.flange,rotor.flange_a);
    connect(rotor.flange_b,bearing.flange_a);
    connect(bearing.flange_b,housing.flange);
    connect(motor.support,housing.flange);
    connect(winding.heatPort,body.port);
    connect(bearing.heatPort,body.port);
    connect(body.port,cooling.port_a);
    connect(cooling.port_b,ambient.port);
    der(supplied)=suppliedPower;
    der(rejected)=coolingPower;
    der(returned)=max(-suppliedPower,0);
  end ElectroThermalMotor;
end ProNativeRound2;
