FROM debian:bookworm-slim AS build

RUN apt-get update \
	&& apt-get install -y --no-install-recommends build-essential zlib1g-dev \
	&& rm -rf /var/lib/apt/lists/*

WORKDIR /src
COPY . .

RUN make clean \
	&& make CFLAGS="-Wall -Wc++-compat -std=c99 -O3"

FROM debian:bookworm-slim

RUN apt-get update \
	&& apt-get install -y --no-install-recommends zlib1g \
	&& rm -rf /var/lib/apt/lists/*

COPY --from=build /src/minigraph /usr/local/bin/minigraph

ENTRYPOINT ["minigraph"]
