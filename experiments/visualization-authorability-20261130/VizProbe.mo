within;
model VizProbe
  parameter Real L(unit="m") = 2;
  parameter Real g(unit="m/s2") = 9.81;
  parameter Real e = 0.8;
  Real theta(unit="rad", start=1, fixed=true);
  Real omega(unit="rad/s", start=0, fixed=true);
  Real x(unit="m");
  Real y(unit="m");
  Real h(unit="m", start=1, fixed=true);
  Real v(unit="m/s", start=0, fixed=true);
  discrete Integer impacts(start=0, fixed=true);
  Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape pendulumRod(
    shapeType="cylinder", r={0,0,0}, lengthDirection={x,y,0},
    widthDirection={0,0,1}, length=L, width=0.025, height=0.025);
  Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape pendulumBob(
    shapeType="sphere", r={x,y,0}, length=0.12, width=0.12, height=0.12);
  Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape fallingMarker(
    shapeType="sphere", r={3,h,0}, length=0.12, width=0.12, height=0.12);
equation
  der(theta) = omega;
  der(omega) = -g/L*sin(theta);
  x = L*sin(theta);
  y = -L*cos(theta);
  der(h) = v;
  der(v) = -g;
  when h <= 0 then
    reinit(v, -e*pre(v));
    impacts = pre(impacts) + 1;
  end when;
  annotation(uses(Modelica(version="4.1.0")),
    Documentation(info="<html><p>One impact only over the experiment horizon. The marker is a point particle, not a finite-radius contact body. Visual sphere sizes are display glyph sizes, not contact radii. Pendulum is a point mass on an ideal massless rod.</p></html>"));
end VizProbe;
