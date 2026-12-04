within;
package LocalLaws
  import T = Modelica.Mechanics.Translational.Components;
  model Original
    T.Fixed wall(s0=0);
    T.Spring spring(c=12,s_rel0=0.1);
    T.Damper damper(d=1.7);
    T.Mass body(m=2,L=0.2,s(start=0.4,fixed=true),v(start=0,fixed=true));
  equation
    connect(wall.flange,spring.flange_a);
    connect(wall.flange,damper.flange_a);
    connect(spring.flange_b,body.flange_a);
    connect(damper.flange_b,body.flange_a);
  end Original;
  model Modified
    T.Fixed base(s0=-0.2);
    T.Spring anchor(c=12,s_rel0=0.1);
    T.Damper drag(d=1.7);
    T.Mass first(m=2,L=0.2,s(start=0.4,fixed=true),v(start=0,fixed=true));
    T.Mass second(m=3,L=0.4,s(start=1.1,fixed=true),v(start=0,fixed=true));
    T.Spring link(c=7,s_rel0=-0.3);
  equation
    connect(base.flange,anchor.flange_a);
    connect(base.flange,drag.flange_a);
    connect(anchor.flange_b,first.flange_a);
    connect(drag.flange_b,first.flange_a);
    // Reversed port orientation: not an assumed left/right sign convention.
    connect(first.flange_b,link.flange_b);
    connect(link.flange_a,second.flange_a);
  end Modified;
  annotation(uses(Modelica(version="4.1.0")));
end LocalLaws;
