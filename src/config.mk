# Uncertain type modifier: tracks only `uncertain double` values. Measured 6.3x fewer
# instructions (8.48G to 1.34G, Atlas/64/Autocorrelation, -S 5) with bit-identical outputs.
ENABLE_UNCERTAIN_TYPE_MODIFIER = ON

SOURCES =\
	main.c\
	utilities.c\
	common.c\
	kernel.c\
	shapley-coalition-value-uxhw.c\
	shapley-coalition-value-monte-carlo.c
