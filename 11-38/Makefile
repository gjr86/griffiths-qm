CXX = clang++
CXXFLAGS = -std=c++17 -Wall 
LDFLAGS  = -L/opt/homebrew/lib -lmatplot

variation: variation.cpp
	$(CXX) $(CXXFLAGS) -I /usr/local/include/eigen3/ -I /usr/local/include/matplotplusplus/1.2.2/include/ $(LDFLAGS) -o variation variation.cpp

clean:
	rm -f variation

clean_all:
	rm -f variation output.txt graphs/TimeEvolution.gif graphs/FirstTwoEigenstates.png
	rm -r /graphs/gifframes/

gif:
	magick -delay 10 -loop 0 graphs/gifframes/frame***.png graphs/TimeEvolution.gif

run: variation
	./variation