function v = vaf(y_meas, y_model)
% VAF  Variance accounted for (%).
v = (1 - var(y_meas(:) - y_model(:))/var(y_meas(:))) * 100;
end
