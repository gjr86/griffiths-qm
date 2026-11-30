CXX = g++
CXXFLAGS = -std=c++17 -Wall 
LDFLAGS  = -L/opt/homebrew/lib -lmatplot

bloch: bloch.cpp
	$(CXX) $(CXXFLAGS) -I /usr/local/include/eigen3/ -I /usr/local/include/matplotplusplus/1.2.2/include/ $(LDFLAGS) -o bloch bloch.cpp

clean:
	rm -f bloch output.txt

run: bloch
	./bloch