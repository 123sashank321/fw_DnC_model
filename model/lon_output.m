function y = lon_output(x, ~, ~)
%LON_OUTPUT Measurement equation y = h(x,u).
%   y = [q; theta; Va; h]: rate gyro, AHRS, pitot tube, barometric altimeter.
%   No sensor responds directly to the controls, so D = 0.

y = [x(3); x(4); sqrt(x(1)^2 + x(2)^2); x(5)];
end
