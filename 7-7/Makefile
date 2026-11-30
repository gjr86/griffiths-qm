CXX = g++
CXXFLAGS = -std=c++17 -Wall 
LDFLAGS  = -L/opt/homebrew/lib -lmatplot

pt: pt.cpp
	$(CXX) $(CXXFLAGS) -I /usr/local/include/eigen3/ -I /usr/local/include/matplotplusplus/1.2.2/include/ $(LDFLAGS) -o pt pt.cpp

clean:
	rm -f pt output.txt

run: pt
	./pt