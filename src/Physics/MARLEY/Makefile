#
# Makefile for GENIE Neutrino Generator
#
# Costas Andreopoulos <c.andreopoulos \at cern.ch>
#

SHELL    = /bin/sh
NAME     = all
MAKEFILE = Makefile

# Include machine specific flags and locations (inc. files & libs)
#
include $(GENIE)/src/make/Make.include

PACKAGE           = Physics/MARLEY
PACKAGE_ABBREV    = PhMARLEY
DICTIONARY        = _ROOT_DICT_$(PACKAGE_ABBREV)
LIBNAME           = libG$(PACKAGE_ABBREV)
EXTRA_EXT_LIBS    =

all     : rootcint lib lib-link
install : install-inc install-lib

# Include standard package makefile targets
#
include $(GENIE)/src/make/Make.std-package-targets

# genie::MarleyDeExcitation de-excites the remnant of the INCL++ cascade with MARLEY. It reads
# the remnant from libGPhNuclSt (INCLNucleus), so it is built against INCL++ (Geant4's) as
# Physics/NuclearDeExcitation is. MARLEY's headers include HepMC3's, whose flags come with
# MARLEY_FLAGS (marley-config).
ifeq ($(strip $(GOPT_ENABLE_MARLEY)),YES)
  # extra flags, include paths, and libraries to link to
  CXXFLAGS               += $(INCL_DFLAGS) $(filter-out -I%,$(MARLEY_FLAGS))
  CPP_INCLUDES           += $(INCL_INCLUDES) $(MARLEY_INCLUDES)
  ROOT_DICT_GEN_INCLUDES += $(MARLEY_INCLUDES)
  EXTRA_EXT_LIBS         += -L$(GENIE_LIB_PATH) -lGPhNuclSt $(MARLEY_LIBRARIES) $(INCL_LIBRARIES)
else
  $(info $(PACKAGE) not built against MARLEY)
endif

FORCE:
