# Assumes pwd is unix. Also - does not provide dependency checks for .h.
ROOT = ..
BIN = $(ROOT)/bin
SRC = $(ROOT)/src
INC = $(ROOT)/include
TOOLS = $(ROOT)/tools

LIBNAME = pracrand
LIBFILE = lib$(LIBNAME).a
LIB = $(BIN)/lib$(LIBNAME).a

BINS = RNG_benchmark RNG_output RNG_test Test_calibration
TARGETS = $(LIB) $(addprefix $(BIN)/,$(BINS))

INCLUDES = $(INC) $(TOOLS)
LIBS = $(BIN)/libpracrand

CXX = g++
# CXXFLAGS = -Wall -Werror -g $(addprefix -I,$(INCLUDES))
# Many, many warnings. Too many to fix at the moment.
CXXFLAGS = -g $(addprefix -I,$(INCLUDES)) -O2
LDFLAGS = $(CXXFLAGS)

ifeq ($(shell uname -s),Linux)
CXXFLAGS += -std=c++11
LDFLAGS += -lpthread
endif

%.o: %.cpp
	$(CXX) -o $@ $(CXXFLAGS) -c $<

all: $(TARGETS)

# Wildcards instead of an explicit file list: upstream adds, removes and
# renames sources between releases without a build system, so an explicit
# list broke on the 0.95 -> 0.96 transition (tests.cpp split, RNGs moved).
SRC_CPPS = $(wildcard $(SRC)/*.cpp $(SRC)/RNGs/*.cpp $(SRC)/RNGs/other/*.cpp)
SRC_OBJS = $(patsubst $(SRC)/%.cpp,%.o,$(SRC_CPPS))

LIB_OBJS = \
	$(addprefix $(SRC)/,$(SRC_OBJS))

$(BIN)/libpracrand.a: $(LIB_OBJS) | bindir
	ar -r $@  $^
	ranlib $@

bindir:
	mkdir -p ../bin

$(BIN)/RNG_benchmark: $(TOOLS)/RNG_benchmark.o $(LIB)
	$(CXX) -o $@ $^ $(LDFLAGS)

$(BIN)/RNG_output: $(TOOLS)/RNG_output.o $(LIB)
	$(CXX) -o $@ $^ $(LDFLAGS)

$(BIN)/RNG_test: $(TOOLS)/RNG_test.o $(LIB)
	$(CXX) -o $@ $^ $(LDFLAGS)

$(BIN)/Test_calibration: $(TOOLS)/Test_calibration.o $(LIB)
	$(CXX) -o $@ $^ $(LDFLAGS)

$(BIN):
	mkdir $@

.PHONY: clean
clean:
	rm -f $(TARGETS)
	find $(ROOT) \( -name "*~" -o -name "*.o" \) -exec rm -f {} \;

