FROM alpine:3.20 AS builder
RUN apk add --no-cache build-base
WORKDIR /src
COPY native ./native
RUN make -C native clean all && strip native/rattleworks native/rattleworks-mcp

FROM alpine:3.20
WORKDIR /app
COPY --from=builder /src/native/rattleworks /usr/local/bin/rattleworks
COPY --from=builder /src/native/rattleworks-mcp /usr/local/bin/rattleworks-mcp
COPY studio ./studio
EXPOSE 7860
ENTRYPOINT ["rattleworks"]
CMD ["spec"]
