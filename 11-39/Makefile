CXX = clang++
CXXFLAGS = -std=c++17 -Wall 
LDFLAGS  = -L/opt/homebrew/lib -lmatplot

variation: variation.cpp
	$(CXX) $(CXXFLAGS) -I /usr/local/include/eigen3/ -I /usr/local/include/matplotplusplus/1.2.2/include/ $(LDFLAGS) -o variation variation.cpp

clean:
	rm -f variation

clean_all:
	rm -f variation output.txt graphs/TimeEvolution_*.gif graphs/FirstTwoEigenstates.png
	rm -f graphs/gifframes/*

gif:
	magick -delay 10 -loop 0 graphs/gifframes/frame****_a.png graphs/TimeEvolution_a.gif
	magick -delay 2 -loop 0 graphs/gifframes/frame****_b.png graphs/TimeEvolution_b.gif
	magick -delay 5 -loop 0 graphs/gifframes/frame****_c.png graphs/TimeEvolution_c.gif

run: variation
	./variation