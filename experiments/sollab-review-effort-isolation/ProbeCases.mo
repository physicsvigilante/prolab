package ProbeCases
  import T = Modelica.Mechanics.Translational;
  model Single
    parameter Modelica.Units.SI.Force u = 1;
    parameter Modelica.Units.SI.Mass m = 2;
    parameter Modelica.Units.SI.TranslationalSpringConstant k = 3;
    T.Components.Fixed anchor;
    T.Components.Spring spring(c=k,s_rel0=0);
    T.Components.Mass body(m=m,s(start=0,fixed=true),v(start=0,fixed=true));
    T.Sources.ConstantForce drive(f_constant=u,useSupport=false);
  equation
    connect(anchor.flange,spring.flange_a);
    connect(spring.flange_b,body.flange_a);
    connect(drive.flange,body.flange_a);
  end Single;
  model Echo
    extends Single;
    T.Sources.Force echo(useSupport=false);
  equation
    echo.f = drive.f_constant;
    connect(echo.flange,body.flange_a);
  end Echo;
  model DirectEcho
    extends Single;
    T.Sources.Force echo(useSupport=false);
  equation
    echo.f = u;
    connect(echo.flange,body.flange_a);
  end DirectEcho;
end ProbeCases;
