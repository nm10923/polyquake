classdef PolyQuake < matlab.apps.AppBase
  % Properties that correspond to app components
  properties (Access = public)
      UIFigure                       matlab.ui.Figure
      MaxXEditField                  matlab.ui.control.NumericEditField
      MaxXEditFieldLabel             matlab.ui.control.Label
      MinXEditField                  matlab.ui.control.NumericEditField
      MinXEditFieldLabel             matlab.ui.control.Label
      StopButton                     matlab.ui.control.Button
      InitialxpositionmSlider        matlab.ui.control.Slider
      InitialxpositionmSliderLabel   matlab.ui.control.Label
      DampingcoefficientNsSlider     matlab.ui.control.Slider
      DampingcoefficientNsSliderLabel  matlab.ui.control.Label
      MassofshaketablekgSlider       matlab.ui.control.Slider
      MassofshaketablekgSliderLabel  matlab.ui.control.Label
      DistancefromEpicenterkmSlider  matlab.ui.control.Slider
      DistancefromEpicenterkmSliderLabel  matlab.ui.control.Label
      HookeConstant                  matlab.ui.control.Slider
      HookeConstantLabel             matlab.ui.control.Label
      StartButton                    matlab.ui.control.Button
      UIAxes                         matlab.ui.control.UIAxes
      GRAVITY = 9.8
      FLOOR_MASS = 50
      BEAM_MASS = 20
  end
  % Public properties that correspond to the Simulink model
   properties (Access = private)
      isRunning = false % is simulation running?
  end
   % Callbacks that handle component events
  methods (Access = private)
      % Button pushed function: StartButton
      function StartButtonPushed(app, event)
          app.isRunning = true;
        
          cla(app.UIAxes);
          axis(app.UIAxes, [-abs(app.MinXEditField.Value) abs(app.MaxXEditField.Value) 0 10]);
          axis(app.UIAxes, 'manual');
          plot = app.UIAxes;

          % initial values
          d = app.DistancefromEpicenterkmSlider.Value;
          f0 = app.GRAVITY * quake_acceleration(d); % quake_acceleration() gives ground acceleration in gs
          init_a = 0.2;
          init_x = app.InitialxpositionmSlider.Value;
          c = app.DampingcoefficientNsSlider.Value;
          k = app.HookeConstant.Value;
          m = app.MassofshaketablekgSlider.Value;
          zeta = c / (2 * sqrt(m/k));
          dt = 0.01667;
          fprintf("d: %f, init_a: %f, init_x: %f, c: %f, k: %f, m: %f, zeta: %f\n", d, f0, init_x, c, k, m, zeta);

          if (zeta) > 1
              uialert(app.UIFigure, "Critically damped/overdamped!!! Adjust your values!!!", "Input");
              return;
          end
          if all([f0, d, init_x, c, k, m] == 0)
              uialert(app.UIFigure, "Some values are zero!!!", "Input");
              close(app.UIFigure);
          end

          upsilon = c / (2*m);
          omega_d = sqrt((k / m) - (upsilon)^2);
          init_v = -(m*init_a + k*init_x) / c;
          c1 = init_x;
          c2 = ((init_v) + upsilon*init_x) / omega_d;
          A = sqrt(c1^2+c2^2);
          phase = atan(-c2/c1);
          fprintf("upsilon: %f, omega_d: %f, init_v: %f, c1: %f, c2: %f, A: %f, phase: %f\n", upsilon, omega_d, init_v, c1, c2, A, phase);

          shaketable = PhysicsObject(init_x, 0, 40, 1, 0, m, 0, 0, 0, 0, 0, 0, true, false, 0.1, 0.2);
          beam = PhysicsObject(0, 4, 10, 1, 0, app.FLOOR_MASS, 0, 0, 0, 0, pi / 2, 0, false, true, 0.1, 0.2);

          %column = PhysicsObject(0, 2, 1, 3, 0, app.BEAM_MASS, 0, 0, 0, 0, 0, 0, false, true, 0.1, 0.2);
          %beam = PhysicsObject(0, 4, 10, 1, 0, app.FLOOR_MASS, 0, 0, 0, 0, 0, 0, false, true, 0.1, 0.2);
          %objects = {shaketable, beam, column};
          objects = {shaketable, beam};

          %joint1 = Joint(shaketable, column, [0, 0.5], [0, -1.5]);
          %joint2 = Joint(beam, column, [0, -0.5], [0, 1.5]);
          %joints = {joint1, joint2};
          joints = {};

          for t = 0:dt:10
            if ~app.isRunning
                break
            end
            % f = quake_frequency(t);
            f = 1;
            omega = 2 * pi * f;
            A_xp = f0 * (omega_d^2 - omega^2) / ((omega_d^2 - omega^2)^2 + (2 * upsilon * omega)^2);
            B_xp = f0 * (2 * upsilon * omega) / ((omega_d^2 - omega^2)^2 + (2* upsilon * omega)^2);
            % general solution to underdamped oscillator given x(0) and
            % x''(0)
            x = @(t) A*exp(-(upsilon*t)) * (cos((omega_d*t)+phase)) + (A_xp* cos(omega*t)) + (B_xp * sin(omega*t));
            a = @(t) A.*exp(upsilon.*t).*( ...
                (upsilon^2 - omega_d^2).*cos(omega_d.*t + phase) ...
                - 2*upsilon*omega_d.*sin(omega_d.*t + phase)) ...
                - A_xp.*omega^2.*cos(omega.*t) ...
                - B_xp.*omega^2.*sin(omega.*t);
            % fprintf("\n%f %f %f <== a, x, size of a\n", a(t), x(t), size(a(t)));
            shaketable.force = [a(t)*m, 0];

            for i = 1:length(objects) 
                body = objects{i};
                body.force = [0, -app.GRAVITY * body.mass];
                body.torque = 0;
            end
            for i = 1:length(joints)
                joints{i}.update();
            end
            % update position
            for i = 1:length(objects) 
                objects{i}.update(dt)
            end
            % check collisions
            for i = 1:length(objects) - 1
                for j = i+1:length(objects)
                    objects{i}.resolve_collision(objects{j});
                end
            end
            % draw objects
            for i = 1:length(objects)
                objects{i}.draw(plot)
            end
            pause(dt); % 60hz
          end
      end
      % Button pushed function: StopButton
      function StopButtonPushed(app, event)
          app.isRunning = false;
      end
      % Value changed function: HookeConstant
      function HookeConstantValueChanged(app, event)
          value = app.HookeConstant.Value;
          k = value;
          m = app.MassofshaketablekgSlider.Value;
          c = sqrt(2*k*m);
          app.DampingcoefficientNsSlider.Limits = [0 c];
      end
      % Value changed function: MassofshaketablekgSlider
      function MassofshaketablekgSliderValueChanged(app, event)
          value = app.MassofshaketablekgSlider.Value;
          m = value;
          k = app.HookeConstant.Value;
          c = sqrt(2*k*m);
          app.DampingcoefficientNsSlider.Limits = [0 c];
      end
  end
  % Component initialization
  methods (Access = private)
      % Create UIFigure and components
      function createComponents(app)
          % Create UIFigure and hide until all components are created
          app.UIFigure = uifigure('Visible', 'off');
          app.UIFigure.Position = [100 100 640 480];
          app.UIFigure.Name = 'MATLAB App';
          % Create UIAxes
          app.UIAxes = uiaxes(app.UIFigure);
          title(app.UIAxes, 'Oscillating shake table')
          xlabel(app.UIAxes, 'X')
          ylabel(app.UIAxes, 'Y')
          zlabel(app.UIAxes, 'Z')
          app.UIAxes.Position = [147 237 371 244];
          % Create StartButton
          app.StartButton = uibutton(app.UIFigure, 'push');
          app.StartButton.ButtonPushedFcn = createCallbackFcn(app, @StartButtonPushed, true);
          app.StartButton.Position = [18 445 100 23];
          app.StartButton.Text = 'Start';
          % Create HookeConstantLabel
          app.HookeConstantLabel = uilabel(app.UIFigure);
          app.HookeConstantLabel.HorizontalAlignment = 'right';
          app.HookeConstantLabel.Position = [10 165 122 22];
          app.HookeConstantLabel.Text = 'Hooke constant (N/m)';
          % Create HookeConstant
          app.HookeConstant = uislider(app.UIFigure);
          app.HookeConstant.Limits = [0 5];
          app.HookeConstant.ValueChangedFcn = createCallbackFcn(app, @HookeConstantValueChanged, true);
          app.HookeConstant.Position = [154 174 150 3];
          app.HookeConstant.Value = 2;
          % Create DistancefromEpicenterkmSliderLabel
          app.DistancefromEpicenterkmSliderLabel = uilabel(app.UIFigure);
          app.DistancefromEpicenterkmSliderLabel.HorizontalAlignment = 'right';
          app.DistancefromEpicenterkmSliderLabel.Position = [10 208 160 22];
          app.DistancefromEpicenterkmSliderLabel.Text = 'Distance from Epicenter (km)';
          % Create DistancefromEpicenterkmSlider
          app.DistancefromEpicenterkmSlider = uislider(app.UIFigure);
          app.DistancefromEpicenterkmSlider.Limits = [0 10];
          app.DistancefromEpicenterkmSlider.Position = [192 217 150 3];
          app.DistancefromEpicenterkmSlider.Value = 1;
          % Create MassofshaketablekgSliderLabel
          app.MassofshaketablekgSliderLabel = uilabel(app.UIFigure);
          app.MassofshaketablekgSliderLabel.HorizontalAlignment = 'right';
          app.MassofshaketablekgSliderLabel.Position = [10 122 136 22];
          app.MassofshaketablekgSliderLabel.Text = 'Mass of shake table (kg)';
          % Create MassofshaketablekgSlider
          app.MassofshaketablekgSlider = uislider(app.UIFigure);
          app.MassofshaketablekgSlider.Limits = [0 50];
          app.MassofshaketablekgSlider.ValueChangedFcn = createCallbackFcn(app, @MassofshaketablekgSliderValueChanged, true);
          app.MassofshaketablekgSlider.Position = [168 131 150 3];
          app.MassofshaketablekgSlider.Value = 2;
          % Create DampingcoefficientNsSliderLabel
          app.DampingcoefficientNsSliderLabel = uilabel(app.UIFigure);
          app.DampingcoefficientNsSliderLabel.HorizontalAlignment = 'right';
          app.DampingcoefficientNsSliderLabel.Position = [7 78 139 22];
          app.DampingcoefficientNsSliderLabel.Text = 'Damping coefficient (N/s)';
          % Create DampingcoefficientNsSlider
          app.DampingcoefficientNsSlider = uislider(app.UIFigure);
          app.DampingcoefficientNsSlider.Limits = [0 5];
          app.DampingcoefficientNsSlider.Position = [168 87 150 3];
          app.DampingcoefficientNsSlider.Value = 2;
          % Create InitialxpositionmSliderLabel
          app.InitialxpositionmSliderLabel = uilabel(app.UIFigure);
          app.InitialxpositionmSliderLabel.HorizontalAlignment = 'right';
          app.InitialxpositionmSliderLabel.Position = [350 207 108 22];
          app.InitialxpositionmSliderLabel.Text = 'Initial x position (m)';
          % Create InitialxpositionmSlider
          app.InitialxpositionmSlider = uislider(app.UIFigure);
          app.InitialxpositionmSlider.Limits = [0 20];
          app.InitialxpositionmSlider.Position = [480 216 150 3];
          % Create StopButton
          app.StopButton = uibutton(app.UIFigure, 'push');
          app.StopButton.ButtonPushedFcn = createCallbackFcn(app, @StopButtonPushed, true);
          app.StopButton.Position = [18 413 100 23];
          app.StopButton.Text = 'Stop';
          % Create MinXEditFieldLabel
          app.MinXEditFieldLabel = uilabel(app.UIFigure);
          app.MinXEditFieldLabel.HorizontalAlignment = 'right';
          app.MinXEditFieldLabel.Position = [29 382 36 22];
          app.MinXEditFieldLabel.Text = 'Min X';
          % Create MinXEditField
          app.MinXEditField = uieditfield(app.UIFigure, 'numeric');
          app.MinXEditField.Position = [80 382 53 22];
          app.MinXEditField.Value = 0;
          % Create MaxXEditFieldLabel
          app.MaxXEditFieldLabel = uilabel(app.UIFigure);
          app.MaxXEditFieldLabel.HorizontalAlignment = 'right';
          app.MaxXEditFieldLabel.Position = [26 347 39 22];
          app.MaxXEditFieldLabel.Text = 'Max X';
          % Create MaxXEditField
          app.MaxXEditField = uieditfield(app.UIFigure, 'numeric');
          app.MaxXEditField.Position = [80 347 53 22];
          app.MaxXEditField.Value = 20;
          % Show the figure after all components are created
          app.UIFigure.Visible = 'on';
      end
  end
  % App creation and deletion
  methods (Access = public)
      % Construct app
      function app = PolyQuake
          % Create UIFigure and components
          createComponents(app)
          % Register the app with App Designer
          registerApp(app, app.UIFigure)
          if nargout == 0
              clear app
          end
      end
      % Code that executes before app deletion
      function delete(app)
          % Delete UIFigure when app is deleted
          delete(app.UIFigure)
      end
  end
end
