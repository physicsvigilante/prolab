within;
model FivePulleySpringTackle
  "Three fixed and two moving ideal pulleys; one spring-loaded carrier"
  import PM=PlanarMechanics;
  import SI=Modelica.Units.SI;
  import V=Sollab.Visualizers;
  parameter SI.Mass mLoad=7 "Total translating mass of load and lower carrier";
  parameter SI.Mass mEffort=2 "Effort mass";
  parameter SI.TranslationalSpringConstant k=80;
  parameter SI.Acceleration g=9.81;
  parameter SI.Position yLoad0=1.0;
  parameter SI.Position yEffort0=2.9;
  parameter SI.Radius R=0.25;
  inner PM.PlanarWorld planarWorld(constantGravity={0,-g},enableAnimation=true,animateWorld=false);
  PM.Parts.Fixed top1(r={0,4.2});
  PM.Parts.Fixed top2(r={1,4.2});
  PM.Parts.Fixed top3(r={2,4.2});
  PM.Parts.Fixed anchor(r={2.25,3.6});
  PM.Parts.Fixed loadBase(r={1,0});
  PM.Parts.Fixed effortBase(r={-0.25,0});
  PM.Joints.Prismatic loadRail(r={0,1},s(start=yLoad0,fixed=true),v(start=0,fixed=true),
    useFlange=true,stateSelect=StateSelect.always,animate=false);
  PM.Joints.Prismatic effortRail(r={0,1},s(start=yEffort0,fixed=true),v(start=0,fixed=false),animate=false);
  PM.Parts.Body load(m=mLoad,I=0,animate=false);
  PM.Parts.Body effort(m=mEffort,I=0,animate=false);
  PM.Parts.FixedTranslation leftMount(r={-0.5,0.55},animate=false);
  PM.Parts.FixedTranslation rightMount(r={0.5,0.55},animate=false);
  PM.Parts.FixedTranslation effortTop(r={0,0.17},animate=false);
  Modelica.Mechanics.Translational.Components.Fixed springBase(s0=0.2);
  Modelica.Mechanics.Translational.Components.Spring spring(c=k,s_rel0=yLoad0-0.2);
  Sollab.Ropes.PlanarRope rope(nPulleys=5,R=fill(R,5),s={-1,1,-1,1,-1},
    animate=true,animateKinematicSpin=true,nArcSegments=12,ropeRadius=0.012,sheaveThickness=0.09);
  V.WeightView loadView(width=0.56,height=0.40,depth=0.21,color={60,126,186},x=load.frame_a.x,yTop=load.frame_a.y+0.20);
  V.WeightView effortView(width=0.29,height=0.34,depth=0.18,color={191,93,58},x=effort.frame_a.x,yTop=effortTop.frame_b.y);
  V.RodView carrier(A={leftMount.frame_b.x,leftMount.frame_b.y,-0.075},
    B={rightMount.frame_b.x,rightMount.frame_b.y,-0.075},radius=0.032,color={95,110,126});
  V.RodView hanger(A={load.frame_a.x,load.frame_a.y+0.20,-0.075},
    B={load.frame_a.x,leftMount.frame_b.y,-0.075},radius=0.028,color={95,110,126});
  V.RodView overhead(A={-0.40,4.63,-0.075},B={2.40,4.63,-0.075},radius=0.052,color={95,110,126});
  V.RodView supports[3](A={{0,4.2,-0.075},{1,4.2,-0.075},{2,4.2,-0.075}},
    B={{0,4.63,-0.075},{1,4.63,-0.075},{2,4.63,-0.075}},each radius=0.024,each color={95,110,126});
  V.RodView anchorSupport(A={2.25,3.6,-0.075},B={2.40,4.63,-0.075},radius=0.018,color={95,110,126});
  V.RodView floor(A={0.65,0,-0.04},B={1.35,0,-0.04},radius=0.025,color={95,110,126});
  V.SpringView springView(A={1,0,0},B={1,load.frame_a.y-0.20,0},coilRadius=0.085,wireRadius=0.014,windings=9);
  SI.Position loadRise=loadRail.s-yLoad0;
  SI.Position effortDrop=yEffort0-effortRail.s;
  SI.Energy energy=0.5*mLoad*loadRail.v^2+0.5*mEffort*effortRail.v^2
     +mLoad*g*loadRise-mEffort*g*effortDrop+0.5*k*loadRise^2;
equation
  connect(loadBase.frame,loadRail.frame_a);
  connect(loadRail.frame_b,load.frame_a);
  connect(effortBase.frame,effortRail.frame_a);
  connect(effortRail.frame_b,effort.frame_a);
  connect(load.frame_a,leftMount.frame_a);
  connect(load.frame_a,rightMount.frame_a);
  connect(effort.frame_a,effortTop.frame_a);
  connect(effortTop.frame_b,rope.frame_start);
  connect(top1.frame,rope.frame_pulley[1]);
  connect(leftMount.frame_b,rope.frame_pulley[2]);
  connect(top2.frame,rope.frame_pulley[3]);
  connect(rightMount.frame_b,rope.frame_pulley[4]);
  connect(top3.frame,rope.frame_pulley[5]);
  connect(anchor.frame,rope.frame_end);
  connect(springBase.flange,spring.flange_a);
  connect(spring.flange_b,loadRail.flange_a);
  annotation(experiment(StartTime=0,StopTime=10,Interval=0.01,Tolerance=1e-10));
end FivePulleySpringTackle;
