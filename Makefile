TARGET = a.out

CXX = g++
CXXFLAGS = -O3 -mfpmath=sse -fstack-protector-all -g \
            -W -Wall -Wextra -Wunused -Wcast-align -Werror \
            -pedantic -pedantic-errors -Wfloat-equal \
            -Wpointer-arith -Wformat-security -Wmissing-format-attribute \
            -Wformat=1 -Wwrite-strings -Wno-long-long \
            -Woverloaded-virtual -Wnon-virtual-dtor -Wcast-qual \
						-Wno-suggest-attribute=format -std=c++11 -O0 \
		-fsanitize=float-divide-by-zero -fsanitize=undefined


SRC = main.cpp solve.cpp



OBJ = $(SRC:.cpp=.o)

$(TARGET): $(OBJ)
	$(CXX) $(CXXFLAGS) -o $(TARGET) $(OBJ)

# Правило для компиляции объектных файлов
%.o: %.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) -c $< -o $@

clean:
	rm -f $(OBJ) $(TARGET)
