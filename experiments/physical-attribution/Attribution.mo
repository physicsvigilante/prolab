within;
package Attribution
  import T = Modelica.Mechanics.Translational.Components;

  model OneReceiver
    T.Fixed support;
    T.Spring elastic(c=12, s_rel0=0);
    T.Damper drag(d=1.7);
    T.Mass load(m=2, s(start=0.2,fixed=true), v(start=0,fixed=true));
  equation
    connect(support.flange, elastic.flange_a);
    connect(support.flange, drag.flange_a);
    connect(elastic.flange_b, load.flange_a);
    connect(drag.flange_b, load.flange_a);
  end OneReceiver;

  // Different instance names and a genuinely different connection graph.
  model SeparateReceivers
    T.Fixed wall;
    T.Spring tether(c=12,s_rel0=0);
    T.Damper dashpot(d=1.7);
    T.Mass leftBody(m=2,s(start=0.2,fixed=true),v(start=0,fixed=true));
    T.Mass rightBody(m=3,s(start=0.4,fixed=true),v(start=0,fixed=true));
    T.Spring coupling(c=7,s_rel0=0.1);
  equation
    connect(wall.flange,tether.flange_a);
    connect(wall.flange,dashpot.flange_a);
    connect(tether.flange_b,leftBody.flange_a);
    connect(dashpot.flange_b,leftBody.flange_a);
    connect(leftBody.flange_b,coupling.flange_a);
    connect(coupling.flange_b,rightBody.flange_a);
  end SeparateReceivers;

  // Both masses share one ideal connection set. Each port has a defined net
  // flow, but the pairwise source-to-receiver allocation is not specified.
  model SharedReceivers
    T.Fixed base;
    T.Spring coil(c=12,s_rel0=0);
    T.Damper brake(d=1.7);
    T.Mass first(m=2,s(start=0.2,fixed=true),v(start=0,fixed=true));
    T.Mass second(m=3,s(start=0.2,fixed=false),v(start=0,fixed=false));
  equation
    connect(base.flange,coil.flange_a);
    connect(base.flange,brake.flange_a);
    connect(coil.flange_b,first.flange_a);
    connect(brake.flange_b,first.flange_a);
    connect(second.flange_a,first.flange_a);
  end SharedReceivers;
  annotation(uses(Modelica(version="4.1.0")));
end Attribution;
