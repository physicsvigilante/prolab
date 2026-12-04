package ResonatorView
  import MB=Modelica.Mechanics.MultiBody;
  model Visible
    extends CoupledEMOscillator(B=0.25);
    // Display only: a rod spanning rails in a uniform perpendicular field.
    // The drawn spring has a positive geometric offset; its native extension
    // is still rod.s relative to the mechanical equilibrium x=0.
    MB.Visualizers.Advanced.Shape rodView(shapeType="box",
      r={rod.s,-ell/2,0},lengthDirection={0,1,0},widthDirection={1,0,0},
      length=ell,width=0.09,height=0.09,color={220,145,45});
    MB.Visualizers.Advanced.Shape upperRail(shapeType="box",
      r={-1.25,ell/2,-0.06},lengthDirection={1,0,0},widthDirection={0,1,0},
      length=2.5,width=0.045,height=0.045,color={100,120,145});
    MB.Visualizers.Advanced.Shape lowerRail(shapeType="box",
      r={-1.25,-ell/2,-0.06},lengthDirection={1,0,0},widthDirection={0,1,0},
      length=2.5,width=0.045,height=0.045,color={100,120,145});
    MB.Visualizers.Advanced.Shape wallView(shapeType="box",
      r={-1.5,-0.32,0},lengthDirection={0,1,0},widthDirection={1,0,0},
      length=0.64,width=0.055,height=0.15,color={100,120,145});
    MB.Visualizers.Advanced.Shape springLink(shapeType="cylinder",
      r={-1.5,0,0},lengthDirection={1,0,0},widthDirection={0,1,0},
      length=rod.s+1.5,width=0.026,height=0.026,color={80,100,115});
  end Visible;
  model Lossless
    extends Visible(R=0);
  end Lossless;
  model Resistive
    extends Visible(R=0.12);
  end Resistive;
end ResonatorView;
