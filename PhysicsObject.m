classdef PhysicsObject < OrientedBoundingBox 
    properties 
        mass
        moment
        velocity 
        force 
        angular_velocity
        torque
        static
        elastic
    end
    methods
        function obj = PhysicsObject(x,y,w,h,theta,m,vx,vy,ax,ay,omega,alpha,s,el)
            obj.pos = [x,y];
            obj.width = w;
            obj.height = h;
            obj.angle = theta;
            obj.mass = m;
            obj.velocity = [vx, vy];
            obj.force = [ax, ay];
            obj.angular_velocity = omega;
            obj.torque = alpha;
            obj.static = s;
            obj.elastic = el;
            obj.moment = (1 / 12) * obj.mass * (obj.width + obj.height)^2;
        end
        function p = local_to_world(obj, local_pt) 
            R = get_rotation_matrix(obj);
            p = local_pt * R' + obj.pos;
        end
        function apply_force(obj, f, point)
            if obj.static 
                return;
            end
            r = point - obj.pos;
            obj.force = obj.force + f;
            obj.torque = obj.torque + r(1)*f(2)-r(2)*f(1); % determinant
        end
        function update(obj,dt)
            if obj.static 
                return
            end
            % forces
            obj.velocity = obj.velocity + (dt * (obj.force / obj.m));
            obj.position = obj.position + (dt * obj.velocity);
            % torque
            obj.angular_velocity = obj.angular_velocity + (dt * (obj.torque / m));
            obj.angle = obj.angle + (dt * obj.angular_velocity);
        end
        function on_collision(obj,obj2) 
            if obj.elastic && obj2.elastic
                % conservation of linear momentum 
                v1f = (obj.velocity * ((obj.mass - obj2.mass) / (obj.mass + obj2.mass))) + ...
                (obj2.velocity * ((2 * obj2.mass) / (obj.mass + obj2.mass)));
                v2f = (obj.velocity * (( 2 * obj.mass ) / (obj.mass + obj2.mass))) + ...
                (obj2.velocity * ((obj2.mass - obj.mass) / (obj.mass + obj2.mass)));
                obj.velocity = v1f; obj2.velocity = v2f;
                % conservation of angular momentum
                omega1f = (obj.angular_velocity * ((obj.moment - obj2.moment) / (obj.moment + obj2.moment))) + ...
                (obj2.angular_velocity * ((2 * obj2.moment) / (obj.moment + obj2.moment)));
                omega2f = (obj.velocity * (( 2 * obj.mass ) / (obj.mass + obj2.mass))) + ...
                (obj2.velocity * ((obj2.mass - obj.mass) / (obj.mass + obj2.mass))); 
                obj.angular_velocity = omega1f; obj2.angular_velocity = omega2f; 
            elseif obj.elastic 
                vf = ((obj.mass * obj.velocity) + (obj2.mass + obj2.velocity)) / (obj.mass + obj2.mass);
                obj.velocity = vf;
                omegaf = ((obj.moment * obj.angular_velocity) + (obj2.moment+ obj2.angular_velocity)) / (obj.moment + obj2.moment);
                obj.angular_velocity = omegaf;
            elseif obj2.elastic
                vf = ((obj.mass * obj.velocity) + (obj2.mass + obj2.velocity)) / (m1 + m2);
                obj2.velocity = vf;
                omegaf = ((obj.moment * obj.angular_velocity) + (obj2.moment+ obj2.angular_velocity)) / (obj.moment + obj2.moment);
                obj2.angular_velocity = omegaf;
            else 
                return;
            end
        end
    end
end