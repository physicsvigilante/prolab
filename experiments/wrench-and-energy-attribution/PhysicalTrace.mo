within;
package PhysicalTrace
  import MB=Modelica.Mechanics.MultiBody;
  import T=Modelica.Mechanics.Translational;
  import R=Modelica.Mechanics.Rotational;
  import E=Modelica.Electrical.Analog;
  model Wrench
    inner MB.World world(enableAnimation=false,gravityType=MB.Types.GravityTypes.NoGravity);
    MB.Parts.Body plate(m=2,r_CM={0,0,0},I_11=0.6,I_22=0.6,I_33=0.4,
      animation=false,enforceStates=true,angles_fixed=true,angles_start={0,0,0.3},
      w_0_fixed=true,r_0(each fixed=true),v_0(each fixed=true));
    MB.Parts.FixedTranslation arm(r={0.5,0.2,0},animation=false);
    MB.Forces.WorldForce push(animation=false,resolveInFrame=MB.Types.ResolveInFrameB.world);
    MB.Forces.WorldTorque twist(animation=false,resolveInFrame=MB.Types.ResolveInFrameB.world);
  equation
    push.force={3,1,0};
    twist.torque={0,0,0.4};
    connect(plate.frame_a,arm.frame_a);
    connect(arm.frame_b,push.frame_b);
    connect(plate.frame_a,twist.frame_b);
  end Wrench;
  // Same component classes, different names, two consecutive rigid arms.
  model ChangedWrench
    inner MB.World world(enableAnimation=false,gravityType=MB.Types.GravityTypes.NoGravity);
    MB.Parts.Body payload(m=2,r_CM={0,0,0},I_11=0.6,I_22=0.6,I_33=0.4,
      animation=false,enforceStates=true,angles_fixed=true,angles_start={0,0,-0.25},
      w_0_fixed=true,r_0(each fixed=true),v_0(each fixed=true));
    MB.Parts.FixedTranslation first(r={0.2,-0.15,0},animation=false);
    MB.Parts.FixedTranslation second(r={0.3,0.5,0},animation=false);
    MB.Forces.WorldForce load(animation=false,resolveInFrame=MB.Types.ResolveInFrameB.world);
    MB.Forces.WorldTorque couple(animation=false,resolveInFrame=MB.Types.ResolveInFrameB.world);
  equation
    load.force={3,1,0};
    couple.torque={0,0,0.4};
    connect(payload.frame_a,first.frame_a);
    connect(first.frame_b,second.frame_a);
    connect(second.frame_b,load.frame_b);
    connect(first.frame_b,couple.frame_b);
  end ChangedWrench;
  model Drive
    E.Sources.ConstantVoltage supply(V=12);
    E.Basic.Ground ground;
    E.Basic.Resistor coil(R=2);
    E.Basic.Inductor inductance(L=0.2,i(start=0,fixed=true));
    E.Basic.RotationalEMF motor(k=0.4);
    R.Components.Inertia rotor(J=0.03);
    R.Components.IdealGearR2T transmission(ratio=10);
    T.Components.Mass carriage(m=2,s(start=0,fixed=true),v(start=0,fixed=true));
    T.Components.Spring returnSpring(c=8,s_rel0=0);
    T.Components.Damper resistance(d=0.8);
    T.Components.Fixed wall;
  equation
    connect(supply.p,coil.p);
    connect(coil.n,inductance.p);
    connect(inductance.n,motor.p);
    connect(motor.n,supply.n);
    connect(supply.n,ground.p);
    connect(motor.flange,rotor.flange_a);
    connect(rotor.flange_b,transmission.flangeR);
    connect(transmission.flangeT,carriage.flange_a);
    connect(carriage.flange_b,returnSpring.flange_a);
    connect(carriage.flange_b,resistance.flange_a);
    connect(returnSpring.flange_b,wall.flange);
    connect(resistance.flange_b,wall.flange);
  end Drive;
  annotation(uses(Modelica(version="4.1.0")));
end PhysicalTrace;
