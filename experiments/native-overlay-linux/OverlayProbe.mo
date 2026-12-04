package OverlayProbe
  import MB=Modelica.Mechanics.MultiBody;
  import T=Modelica.Mechanics.Translational.Components;
  model Base
    parameter Modelica.Units.SI.Mass m=2;
    parameter Modelica.Units.SI.TranslationalSpringConstant k=8;
    parameter Modelica.Units.SI.Position x0=0.6;
    parameter Modelica.Units.SI.Length rest=0.4;
    T.Fixed anchor(s0=0);
    T.Spring spring(c=k,s_rel0=rest);
    T.Mass body(m=m,s(start=x0,fixed=true),v(start=0,fixed=true));
    MB.Visualizers.Advanced.Shape box(shapeType="box",r={body.s,0,0},
      r_shape={-0.12,0,0},lengthDirection={1,0,0},widthDirection={0,1,0},
      length=0.24,width=0.18,height=0.14,color={90,150,210});
    MB.Visualizers.Advanced.Shape springLine(shapeType="cylinder",r={0,0,0},
      lengthDirection={1,0,0},widthDirection={0,1,0},length=body.s,
      width=0.025,height=0.025,color={110,110,110});
  equation
    connect(anchor.flange,spring.flange_a);
    connect(spring.flange_b,body.flange_a);
  end Base;
  model Changed
    extends Base(k=18);
  end Changed;
  // Template-only scene, not a physical PlanarWorld. The nested identifiers
  // deliberately match the unchanged Sollab exporter's template interface.
  model ArrowPair
    MB.Visualizers.Advanced.Shape arrowLine(shapeType="cylinder",r={0,0,0},
      lengthDirection={1,0,0},widthDirection={0,1,0},
      length=0.12,width=0.013,height=0.013,color={0,150,0});
    MB.Visualizers.Advanced.Shape arrowHead(shapeType="cone",r={0.12,0,0},
      lengthDirection={1,0,0},widthDirection={0,1,0},
      length=0.052,width=0.042,height=0.042,color={0,150,0});
  end ArrowPair;
  model TemplateGroup
    ArrowPair gravityArrow;
  end TemplateGroup;
  model TemplateScene
    TemplateGroup planarWorld;
  end TemplateScene;
end OverlayProbe;
