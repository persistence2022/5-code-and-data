function validate_study_config(cfg)
expected=struct('FAT',90,'Nref',2e6,'Nknee',1e7,'high_exponent',3,'low_exponent',5);
assert(isfield(cfg,'sn') && isstruct(cfg.sn),'study:unsupportedSN','Missing fixed S-N configuration.');
names=fieldnames(expected);
for k=1:numel(names)
 n=names{k};assert(isfield(cfg.sn,n) && isequal(cfg.sn.(n),expected.(n)), ...
  'study:unsupportedSN','Unsupported S-N setting %s: the implemented law is fixed FAT90, Nref=2e6, Nknee=1e7, m=3/5.',n);
end
end
