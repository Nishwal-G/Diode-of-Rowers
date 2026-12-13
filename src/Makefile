CXX ?= c++
EIGEN_DIR ?= ../vendor/eigen3
CPPFLAGS += -I. -isystem $(EIGEN_DIR) -DEIGEN_MPL2_ONLY
CXXFLAGS ?= -O3 -Wall -Wextra
SOURCES = main.cpp Simulation.cpp PhysicsEngine.cpp
OBJECTS = $(SOURCES:.cpp=.o)

all: rowers

rowers: $(OBJECTS)
	$(CXX) $(LDFLAGS) -o $@ $^ $(LDLIBS)

%.o: %.cpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 -MMD -MP -c $< -o $@

clean:
	rm -f rowers $(OBJECTS) $(OBJECTS:.o=.d)

distclean: clean
help:
	@echo 'make builds rowers with the included Eigen headers. make clean removes build products.'
.PHONY: all clean distclean help
-include $(OBJECTS:.o=.d)
