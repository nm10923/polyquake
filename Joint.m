classdef Joint < handle
    properties 
        body_a
        body_b
        anchor_a
        anchor_b
        stiffness = 1000
        damping = 20
        break_force = 5000
        broken = false
        current_force
        angular_stiffness = 5000
        angular_damping = 50 
        break_torque = 1000
        rest_angle = 0
    end
    methods 
        function obj = Joint(ba,bb,aa,ab) 
            obj.body_a = ba; obj.body_b = bb;
            obj.anchor_a = aa; obj.anchor_b = ab;
            obj.rest_angle = bb.angle - ba.angle;
        end
        function update(obj)
            if obj.broken
                return;
            end
            angle_error = obj.body_b.angle - obj.body_a.angle - obj.rest_angle;
            angular_error = obj.body_b.angular_velocity - obj.body_a.angular_velocity;
            T = obj.angular_stiffness * angle_error + obj.angular_damping * angular_error;
            if abs(T) > obj.break_torque
                obj.broken = true;
                obj.current_force = 0;
                fprintf("Broken!!!! @ torque\n")
                return;
            end
            obj.body_a.torque = obj.body_a.torque + T;
            obj.body_b.torque = obj.body_b.torque - T;
            pa = obj.body_a.local_to_world(obj.anchor_a);
            pb = obj.body_b.local_to_world(obj.anchor_b);
            va = obj.body_a.pt_velocity(pa);
            vb = obj.body_b.pt_velocity(pb);
            displacement = pb - pa;
            velocity = vb - va;
            f = (obj.stiffness * displacement) + (obj.damping * velocity);
            obj.current_force = f;
            if obj.current_force > obj.break_force 
                obj.broken = true;
                obj.current_force = 0;
                fprintf("Broken!!!! @ force\n")
                return;
            end
            obj.body_a.apply_force(f, pa);
            obj.body_b.apply_force(f, pb);

        end
    end
end