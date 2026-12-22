MODULES := sgp4 mathtimelib astrolib msis dtm

.PHONY: all test clean $(MODULES)

all test clean: $(MODULES)

$(MODULES):
	$(MAKE) -C $@ $(filter all test clean,$(MAKECMDGOALS))
